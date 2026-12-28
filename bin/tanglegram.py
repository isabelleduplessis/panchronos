#!/usr/bin/env python3
"""Create rooted pairwise or four-tree tanglegram comparisons."""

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


def draw_tree(ax, tree, side, y_positions, width=0.72, root_x=None, tip_label_side=None):
    """Draw a rectangular tree, aligning its tips toward the center."""
    if root_x is None:
        root_x = 0.05 if side == "left" else 1.95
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
        return root_x + fraction * width if side == "left" else root_x - fraction * width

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

    tip_x = root_x + width if side == "left" else root_x - width
    for tip in tree.get_terminals():
        y = node_y[tip]
        label_side = tip_label_side if tip_label_side is not None else ("left" if side == "left" else "right")
        if label_side == "left":
            ax.text(tip_x - 0.015, y, tip.name, ha="right", va="center", fontsize=8)
        elif label_side == "right":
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


def make_four_tree_comparison(tree_paths, labels, output_prefix, outgroup_name):
    trees = []
    tip_sets = []
    for tree_path in tree_paths:
        tree, tips = read_tree(tree_path)
        trees.append(tree)
        tip_sets.append(tips)

    shared = set.intersection(*tip_sets)
    if outgroup_name not in shared:
        raise ValueError(
            f"Outgroup {outgroup_name!r} must be present in all four trees to root the comparison."
        )
    if len(shared) < 2:
        raise ValueError(f"Only {len(shared)} taxa are shared by all four trees; at least two are required.")

    trees = [retain_shared_and_root(tree, shared, outgroup_name) for tree in trees]
    print(
        f"Four-tree comparison uses {len(shared)} taxa shared by all trees; "
        f"omitted taxa per tree: {[len(tips - shared) for tips in tip_sets]}."
    )

    tree_width = 1.35
    gap_width = 1.25
    step = tree_width + gap_width
    fig_width = 4 * tree_width + 3 * gap_width + 4.5
    fig_height = max(7.0, 2.2 + 0.27 * len(shared))
    fig, ax = plt.subplots(figsize=(fig_width, fig_height))
    tip_positions = []
    tip_x_positions = []

    for index, (tree, label) in enumerate(zip(trees, labels)):
        side = "right" if index % 2 == 0 else "left"
        column_left = index * step
        root_x = column_left + tree_width if side == "right" else column_left
        order = [tip.name for tip in tree.get_terminals()]
        y_positions = {name: position for position, name in enumerate(order)}
        outer_label_side = "left" if index == 0 else "right" if index == 3 else ""
        y_by_tip, tip_x = draw_tree(
            ax,
            tree,
            side,
            y_positions,
            width=tree_width,
            root_x=root_x,
            tip_label_side=outer_label_side,
        )
        tip_positions.append(y_by_tip)
        tip_x_positions.append(tip_x)
        ax.text(column_left + tree_width / 2, len(shared) + 0.5, label,
                ha="center", va="bottom", fontsize=11, weight="bold")

    # Link each taxon's position between adjacent trees, in the requested order.
    for tree_index in range(3):
        for name in sorted(shared):
            ax.plot(
                [tip_x_positions[tree_index], tip_x_positions[tree_index + 1]],
                [tip_positions[tree_index][name], tip_positions[tree_index + 1][name]],
                color="#80a8bb",
                alpha=0.48,
                linewidth=0.6,
                zorder=1,
            )

    ax.set_title(
        f"Core → Threshold → Ancient only → Accessory · rooted on {outgroup_name} "
        f"· {len(shared)} taxa shared by all four",
        fontsize=15,
        pad=22,
    )
    ax.set_xlim(-2.2, 4 * step - gap_width + 2.2)
    ax.set_ylim(-0.7, len(shared) + 1.1)
    ax.set_axis_off()
    fig.tight_layout()
    output_prefix = Path(output_prefix)
    fig.savefig(f"{output_prefix}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{output_prefix}.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trees", type=Path, nargs="+")
    parser.add_argument("--labels", nargs="+", required=True)
    parser.add_argument("--outgroup", required=True)
    parser.add_argument("--output-prefix", required=True)
    args = parser.parse_args()
    if len(args.trees) != len(args.labels):
        parser.error("provide exactly one --labels value for each tree")
    if len(args.trees) == 2:
        make_tanglegram(args.trees[0], args.trees[1], args.labels, args.output_prefix, args.outgroup)
    elif len(args.trees) == 4:
        make_four_tree_comparison(args.trees, args.labels, args.output_prefix, args.outgroup)
    else:
        parser.error("provide either two trees for a pairwise comparison or four for the four-tree comparison")


if __name__ == "__main__":
    main()