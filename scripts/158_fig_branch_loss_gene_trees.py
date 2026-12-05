#!/bigdata/stajichlab/lshad003/condaenvs/rf_py39/bin/python3
# Gene trees for three orthogroups consistent with loss on the Akkermansia branch.
# Candidate tips green, free-living grey. Midpoint rooted. Support values shown.
# Paralogous tips from one genome are numbered so duplicate labels are distinguishable.
import os, sys, collections
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ete3 import Tree

B = "/bigdata/stajichlab/lshad003/ch3-chitin-evolution"
D = B + "/results/pangenome/branch_loss_gene_trees"
OUT = D + "/Figure_branch_loss_gene_trees"
OGS = ["OG0001319", "OG0001318", "OG0001339"]
GREEN, GREY = "#1b7837", "#6a6a6a"

def base(name):
    s = name.split("|")[0]
    if s.startswith("NOVEL"):
        return "candidate " + s.split("_")[1], GREEN
    return s.split("_rep")[0], GREY

def make_labels(leaves):
    raw = [base(l.name) for l in leaves]
    counts = collections.Counter(t for t, _ in raw)
    seen = collections.Counter()
    out = {}
    for l, (t, c) in zip(leaves, raw):
        if counts[t] > 1:
            seen[t] += 1
            out[l.name] = ("%s (%d)" % (t, seen[t]), c)
        else:
            out[l.name] = (t, c)
    return out

def draw(t, ax, title):
    t.set_outgroup(t.get_midpoint_outgroup())
    t.ladderize()
    leaves = t.get_leaves()
    lab = make_labels(leaves)
    ypos = {l.name: i for i, l in enumerate(leaves)}
    X, Y = {}, {}
    for n in t.traverse("preorder"):
        X[n] = (X[n.up] + n.dist) if n.up else 0.0
    for n in t.traverse("postorder"):
        Y[n] = ypos[n.name] if n.is_leaf() else sum(Y[k] for k in n.get_children())/len(n.get_children())
    for n in t.traverse():
        if n.up:
            ax.plot([X[n.up], X[n]], [Y[n], Y[n]], color="#333333", lw=0.9, zorder=1)
        if not n.is_leaf():
            ys = [Y[k] for k in n.get_children()]
            ax.plot([X[n], X[n]], [min(ys), max(ys)], color="#333333", lw=0.9, zorder=1)
    xmax = max(X[l] for l in leaves)
    for l in leaves:
        txt, col = lab[l.name]
        ax.text(X[l] + xmax*0.02, ypos[l.name], txt, va="center", fontsize=7, color=col)
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_xlim(-xmax*0.03, xmax*1.60)
    ax.set_ylim(-2.2, len(leaves))
    ax.axis("off")
    return xmax

fig, axes = plt.subplots(1, 3, figsize=(14.5, 6.0))
for ax, og in zip(axes, OGS):
    p = "%s/%s_tree.txt" % (D, og)
    if not os.path.exists(p): sys.exit("REFUSED: missing " + p)
    t = Tree(p)
    lv = t.get_leaves()
    n_nov = sum(1 for l in lv if l.name.startswith("NOVEL"))
    n_gen = len(set(base(l.name)[0] for l in lv if not l.name.startswith("NOVEL")))
    print("%s: %d tips, %d candidate, %d free-living from %d genera"
          % (og, len(lv), n_nov, len(lv)-n_nov, n_gen))
    xmax = draw(t, ax, "%s   %d candidate, %d free-living tips (%d genera)"
                % (og, n_nov, len(lv)-n_nov, n_gen))
    ax.plot([0, xmax*0.2], [-1.2, -1.2], color="#333333", lw=1.4)
    ax.text(xmax*0.1, -1.9, "%.2f substitutions per site" % (xmax*0.2),
            ha="center", fontsize=7, color="#6a6a6a")
fig.tight_layout()
for e in ("pdf", "png"):
    fig.savefig("%s.%s" % (OUT, e), dpi=300, bbox_inches="tight")
    print("wrote %s.%s" % (OUT, e))
