#!/usr/bin/env python3
"""Rename Panaroo gene clusters matching protein marker queries via TBLASTN."""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import NamedTuple


class Hit(NamedTuple):
    query: str
    subject: str
    identity: float
    query_coverage: float
    bitscore: float


def fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence: list[str] = []
    with path.open(encoding="utf-8") as fasta:
        for line in fasta:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence)))
                header = line[1:]
                sequence = []
            elif header is not None:
                sequence.append(line.strip())
    if header is not None:
        records.append((header, "".join(sequence)))
    if not records or any(not sequence for _, sequence in records):
        raise ValueError(f"FASTA contains no records or an empty sequence: {path}")
    return records


def fasta_id(header: str) -> str:
    """Use the standard FASTA identifier (the first whitespace-delimited token)."""
    fields = header.split(maxsplit=1)
    if not fields:
        raise ValueError("FASTA record has an empty header")
    return fields[0]

def canonical_gene_id(identifier: str) -> str:
    """Match Panaroo IDs after the workflow's existing ``~`` to ``_`` cleanup."""
    return identifier.replace("~", "_")


def reference_id_aliases(reference_ids: list[str]) -> dict[str, str]:
    """Map canonicalized graph/list IDs back to reference FASTA IDs."""
    aliases: dict[str, str] = {}
    for reference_id in reference_ids:
        alias = canonical_gene_id(reference_id)
        previous = aliases.get(alias)
        if previous is not None and previous != reference_id:
            raise ValueError(
                "Panaroo gene identifiers collide after replacing '~' with '_': "
                f"{previous!r} and {reference_id!r} both become {alias!r}"
            )
        aliases[alias] = reference_id
    return aliases


def renamed_gene_id(identifier: str, names: dict[str, str], aliases: dict[str, str]) -> str:
    """Resolve IDs from the graph, gene list, or Rtab to the renamed reference ID."""
    reference_id = aliases.get(canonical_gene_id(identifier))
    if reference_id is not None:
        return names[reference_id]
    return canonical_gene_id(identifier)


def ensure_unique_ids(records: list[tuple[str, str]], label: str) -> list[str]:
    ids = [fasta_id(header) for header, _ in records]
    seen: set[str] = set()
    duplicates: set[str] = set()
    for identifier in ids:
        if identifier in seen:
            duplicates.add(identifier)
        seen.add(identifier)
    if duplicates:
        raise ValueError(f"Duplicate {label} FASTA identifiers: {', '.join(sorted(duplicates))}")
    return ids


def blast_hits(
    query: Path,
    reference: Path,
    min_query_coverage: float,
    min_identity: float,
) -> dict[tuple[str, str], Hit]:
    result = subprocess.run(
        [
            "tblastn",
            "-query",
            str(query),
            "-subject",
            str(reference),
            "-outfmt",
            "6 qseqid sseqid pident qcovhsp bitscore",
            "-max_target_seqs",
            "1000000",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    best: dict[tuple[str, str], Hit] = {}
    for line in result.stdout.splitlines():
        query_id, subject_id, identity, coverage, bitscore = line.split("\t")
        hit = Hit(query_id, subject_id, float(identity), float(coverage), float(bitscore))
        if hit.identity < min_identity or hit.query_coverage < min_query_coverage:
            continue
        pair = (hit.query, hit.subject)
        previous = best.get(pair)
        if previous is None or (hit.bitscore, hit.identity, hit.query_coverage) > (
            previous.bitscore,
            previous.identity,
            previous.query_coverage,
        ):
            best[pair] = hit
    return best


def assign_names(
    reference_ids: list[str], query_ids: list[str], hits: dict[tuple[str, str], Hit]
) -> tuple[dict[str, str], dict[str, Hit]]:
    """Assign each reference cluster to its strongest qualifying marker hit."""
    best_for_subject: dict[str, Hit] = {}
    for hit in hits.values():
        previous = best_for_subject.get(hit.subject)
        if previous is None or (hit.bitscore, hit.identity, hit.query_coverage, -query_ids.index(hit.query)) > (
            previous.bitscore,
            previous.identity,
            previous.query_coverage,
            -query_ids.index(previous.query),
        ):
            best_for_subject[hit.subject] = hit

    clusters_by_query: dict[str, list[Hit]] = defaultdict(list)
    for hit in best_for_subject.values():
        clusters_by_query[hit.query].append(hit)

    # Preferred names for matching clusters: marker for a single hit, marker1... for paralogous clusters.
    preferred: dict[str, str] = {}
    assigned_hits: dict[str, Hit] = {}
    for query_id in query_ids:
        marker_hits = sorted(
            clusters_by_query.get(query_id, []),
            key=lambda hit: (-hit.bitscore, -hit.identity, -hit.query_coverage, hit.subject),
        )
        for index, hit in enumerate(marker_hits, start=1):
            preferred[hit.subject] = query_id if len(marker_hits) == 1 else f"{query_id}{index}"
            assigned_hits[hit.subject] = hit

    # Preserve preferred marker names and resolve any collision with existing or generated identifiers.
    preferred = {subject: canonical_gene_id(name) for subject, name in preferred.items()}
    reserved = set(preferred.values())
    used: set[str] = set()
    names: dict[str, str] = {}
    for reference_id in reference_ids:
        if reference_id in preferred:
            candidate = preferred[reference_id]
            if candidate in used:
                suffix = 1
                while f"{candidate}{suffix}" in used or f"{candidate}{suffix}" in reserved:
                    suffix += 1
                candidate = f"{candidate}{suffix}"
            names[reference_id] = candidate
            used.add(candidate)

    for reference_id in reference_ids:
        if reference_id in names:
            continue
        candidate = canonical_gene_id(reference_id)
        if candidate in used or candidate in reserved:
            suffix = 1
            while f"{candidate}{suffix}" in used or f"{candidate}{suffix}" in reserved:
                suffix += 1
            candidate = f"{candidate}{suffix}"
        names[reference_id] = candidate
        used.add(candidate)

    if len(set(names.values())) != len(names):
        raise ValueError("Could not produce unique final gene identifiers")
    return names, assigned_hits


def rewrite_fasta(
    source: Path, destination: Path, names: dict[str, str], aliases: dict[str, str]
) -> None:
    temporary = destination.with_name(destination.name + ".tmp")
    with source.open(encoding="utf-8") as input_fasta, temporary.open("w", encoding="utf-8") as output_fasta:
        for line in input_fasta:
            if line.startswith(">"):
                header = line[1:].rstrip("\r\n")
                identifier = fasta_id(header)
                suffix = header[len(identifier) :]
                output_fasta.write(f">{renamed_gene_id(identifier, names, aliases)}{suffix}\n")
            else:
                output_fasta.write(line)
    temporary.replace(destination)


def rewrite_rtab(
    source: Path, destination: Path, names: dict[str, str], aliases: dict[str, str]
) -> None:
    temporary = destination.with_name(destination.name + ".tmp")
    with source.open(encoding="utf-8", newline="") as input_table, temporary.open(
        "w", encoding="utf-8", newline=""
    ) as output_table:
        reader = csv.reader(input_table, delimiter="\t")
        writer = csv.writer(output_table, delimiter="\t", lineterminator="\n")
        for row in reader:
            if row:
                row[0] = renamed_gene_id(row[0], names, aliases)
            writer.writerow(row)
    temporary.replace(destination)


def rewrite_graph(
    source: Path, destination: Path, names: dict[str, str], aliases: dict[str, str]
) -> None:
    name_line = re.compile(r'^(\s*name\s+")([^"]*)(".*)$')
    temporary = destination.with_name(destination.name + ".tmp")
    with source.open(encoding="utf-8") as input_graph, temporary.open("w", encoding="utf-8") as output_graph:
        for line in input_graph:
            match = name_line.match(line.rstrip("\r\n"))
            if match:
                old_name = match.group(2)
                line = f"{match.group(1)}{renamed_gene_id(old_name, names, aliases)}{match.group(3)}\n"
            output_graph.write(line)
    temporary.replace(destination)


def write_mapping(
    path: Path,
    reference_ids: list[str],
    names: dict[str, str],
    hits: dict[str, Hit],
) -> None:
    with path.open("w", encoding="utf-8", newline="") as mapping:
        writer = csv.writer(mapping, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "original_panaroo_gene_name",
                "renamed_gene_name",
                "matched_interest_gene",
                "percent_identity",
                "query_coverage",
            ]
        )
        for reference_id in reference_ids:
            hit = hits.get(reference_id)
            writer.writerow(
                [
                    reference_id,
                    names[reference_id],
                    hit.query if hit else "",
                    f"{hit.identity:.2f}" if hit else "",
                    f"{hit.query_coverage:.2f}" if hit else "",
                ]
            )


def annotate(args: argparse.Namespace) -> None:
    reference_records = fasta_records(args.reference)
    query_records = fasta_records(args.queries)
    reference_ids = ensure_unique_ids(reference_records, "Panaroo reference")
    query_ids = ensure_unique_ids(query_records, "interest query")
    aliases = reference_id_aliases(reference_ids)
    hits = blast_hits(args.queries, args.reference, args.min_query_coverage, args.min_identity)
    names, assigned_hits = assign_names(reference_ids, query_ids, hits)

    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    rewrite_fasta(args.reference, output / args.reference.name, names, aliases)
    rewrite_rtab(args.rtab, output / args.rtab.name, names, aliases)
    rewrite_graph(args.graph, output / args.graph.name, names, aliases)

    rewritten_gene_list = output / (args.gene_list.name + ".tmp")
    with args.gene_list.open(encoding="utf-8") as source, rewritten_gene_list.open(
        "w", encoding="utf-8"
    ) as destination:
        for line in source:
            old_name = line.rstrip("\r\n")
            destination.write(f"{renamed_gene_id(old_name, names, aliases)}\n")
    rewritten_gene_list.replace(output / args.gene_list.name)

    aligned_output = output / "aligned_gene_sequences.renamed"
    aligned_output.mkdir(exist_ok=True)
    for alignment in sorted(args.alignments.glob("*")):
        if not alignment.is_file():
            continue
        old_name = alignment.name
        for extension in (".aln.fas", ".fasta", ".fas"):
            if old_name.endswith(extension):
                old_name = old_name[: -len(extension)]
                break
        new_name = renamed_gene_id(old_name, names, aliases) + alignment.name[len(old_name) :]
        destination = aligned_output / new_name
        if destination.exists():
            raise ValueError(f"Renamed alignment filename collision: {destination.name}")
        shutil.copy2(alignment, destination)

    shutil.rmtree(args.alignments)
    aligned_output.rename(args.alignments)

    write_mapping(output / "gene_name_mapping.tsv", reference_ids, names, assigned_hits)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument("--rtab", type=Path, required=True)
    parser.add_argument("--graph", type=Path, required=True)
    parser.add_argument("--gene-list", type=Path, required=True)
    parser.add_argument("--alignments", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--min-query-coverage", type=float, default=70.0)
    parser.add_argument("--min-identity", type=float, default=30.0)
    args = parser.parse_args()
    if not 0 <= args.min_query_coverage <= 100:
        parser.error("--min-query-coverage must be between 0 and 100")
    if not 0 <= args.min_identity <= 100:
        parser.error("--min-identity must be between 0 and 100")
    annotate(args)


if __name__ == "__main__":
    main()
