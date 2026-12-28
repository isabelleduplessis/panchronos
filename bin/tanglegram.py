#!/usr/bin/env python3
"""Create rooted tanglegrams for two phylogenies using only shared taxa."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from Bio import Phylo


def read_tree(tree_path: Path):
    tree = Phylo.read(str(tree_path), "newick")
    tips = [tip.name for tip in tree.get_terminals()]
    if any(not name for name in tips):
        raise ValueError(f"Tree contains an unnamed tip: {tree_path}")
    if len(tips) != len(set(tips)):
        raise ValueError(f"Tree contains duplicate tip names: {tree_path}")
    return tree, set(tips)


def retain_shared_and_root(tree, shared_tips, outgroup_name):
    for tip in list(tree.get_terminals()):
        if tip.name not in shared_tips:
            tree.prune(tip)

    outgroup_tips = [tip for tip in tree.get_terminals() if tip.name == outgroup_name]
    if len(outgroup_tips) != 1:
        raise ValueError(
            f"Expected one shared outgroup tip named {outgroup_name!r}; "
            f"found {len(outgroup_tips)}."
        )
    tree.root_with_outgroup(outgroup_tips[0])
    tree.rooted = True
    return tree


def draw_tree(ax, tree, side, y_positions, width=0.72):
    """Draw a rectangular tree, aligning its tips toward the center."""
    depths = {}

    def get_depth(clade, depth):
        depths[clade] = depth
        for child in clade.clades:
            branch_length = child.branch_length
            step = 1.0 if branch_length is None else max(0.0, branch_length)
            get_depth(child, depth + step)

    get_depth(tree.root, 0.0)
    max_depth = max(depths.values())
    if max_depth == 0:
        max_depth = 1.0

    def x_position(clade):
        depth = depths[clade]
        if clade.is_terminal():
            depth = max_depth
        fraction = depth / max_depth
        return 0.05 + fraction * width if side == "left" else 1.95 - fraction * width

    node_y = {}

    def assign_y(clade):
        if clade.is_terminal():
            node_y[clade] = y_positions[clade.name]
        else:
            child_positions = [assign_y(child) for child in clade.clades]
            node_y[clade] = sum(child_positions) / len(child_positions)
        return node_y[clade]

    assign_y(tree.root)

    for parent in tree.find_clades(order="preorder"):
        if parent.is_terminal():
            continue
        child_ys = [node_y[child] for child in parent.clades]
        parent_x = x_position(parent)
        ax.plot(
            [parent_x, parent_x],
            [min(child_ys), max(child_ys)],
            color="#263746",
            linewidth=0.8,
            zorder=2,
        )
        for child in parent.clades:
            child_x = x_position(child)
            ax.plot(
                [parent_x, child_x],
                [node_y[child], node_y[child]],
                color="#263746",
                linewidth=0.8,
                zorder=2,
            )

    tip_x = 0.05 + width if side == "left" else 1.95 - width
    for tip in tree.get_terminals():
        y = node_y[tip]
        if side == "left":
            ax.text(tip_x - 0.015, y, tip.name, ha="right", va="center", fontsize=8)
        else:
            ax.text(tip_x + 0.015, y, tip.name, ha="left", va="center", fontsize=8)
    return {tip.name: node_y[tip] for tip in tree.get_terminals()}, tip_x


def make_tanglegram(tree1, tree2, labels, output_prefix, outgroup_name):
    tree1, tips1 = read_tree(tree1)
    tree2, tips2 = read_tree(tree2)
    shared = tips1 & tips2
    if outgroup_name not in shared:
        raise ValueError(
            f"Outgroup {outgroup_name!r} must be present in both trees to root the comparison."
        )
    if len(shared) < 2:
        raise ValueError(f"Trees have only {len(shared)} shared taxa; at least two are required.")

    tree1 = retain_shared_and_root(tree1, shared, outgroup_name)
    tree2 = retain_shared_and_root(tree2, shared, outgroup_name)
    print(
        f"Tanglegram uses {len(shared)} shared taxa; omitted "
        f"{len(tips1 - shared)} from {labels[0]} and {len(tips2 - shared)} from {labels[1]}."
    )

    output_prefix = Path(output_prefix)

    tips_in_order1 = [tip.name for tip in tree1.get_terminals()]
    y_positions1 = {name: index for index, name in enumerate(tips_in_order1)}
    tips_in_order2 = [tip.name for tip in tree2.get_terminals()]
    y_positions2 = {name: index for index, name in enumerate(tips_in_order2)}
    height = max(4.5, 1.8 + 0.28 * len(shared))

    fig, ax = plt.subplots(figsize=(15, height))
    y1, x1 = draw_tree(ax, tree1, "left", y_positions1)
    y2, x2 = draw_tree(ax, tree2, "right", y_positions2)

    for name in sorted(shared):
        ax.plot(
            [x1 + 0.025, x2 - 0.025],
            [y1[name], y2[name]],
            color="#80a8bb",
            alpha=0.52,
            linewidth=0.65,
            zorder=1,
        )

    ax.text(0.41, len(shared) + 0.15, labels[0], ha="center", va="bottom", fontsize=11, weight="bold")
    ax.text(1.59, len(shared) + 0.15, labels[1], ha="center", va="bottom", fontsize=11, weight="bold")
    ax.set_title(
        f"Tanglegram rooted on {outgroup_name} · {len(shared)} shared taxa "
        f"· omitted {len(tips1 - shared)} / {len(tips2 - shared)}",
        fontsize=13,
        pad=18,
    )
    ax.set_xlim(-0.65, 2.6)
    ax.set_ylim(-0.7, len(shared) + 0.7)
    ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(f"{output_prefix}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{output_prefix}.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tree1", type=Path)
    parser.add_argument("tree2", type=Path)
    parser.add_argument("--labels", nargs=2, required=True, metavar=("TREE1", "TREE2"))
    parser.add_argument("--outgroup", required=True)
    parser.add_argument("--output-prefix", required=True)
    args = parser.parse_args()
    make_tanglegram(args.tree1, args.tree2, args.labels, args.output_prefix, args.outgroup)


if __name__ == "__main__":
    main()