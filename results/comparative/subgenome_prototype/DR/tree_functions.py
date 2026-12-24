"""
tree_functions.py -- what the tree steps share (DR34, DR36, DR37): reading alignments, and small operations on trees.

A tree is made of nodes [name or annotation, length, children]. A tip has no children.
"""
import re


def read_fa(p):
    d, n = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
        elif n: d[n].append(l.upper())
    return {k: "".join(v) for k, v in d.items()}


def codons(s):
    """The codons of an aligned sequence, None where there is a gap, an ambiguity or a stop."""
    c = [s[i:i+3] for i in range(0, len(s) - 2, 3)]
    return [x if set(x) <= set("ACGT") and x not in ("TAA", "TAG", "TGA") else None for x in c]


def usable(fa, least=100):
    """Columns with a codon in half of the copies or more, and the copies that fill half of those (100 codons at least)."""
    C = {n: codons(s) for n, s in fa.items()}
    L = min(map(len, C.values()))
    col = [i for i in range(L) if 2*sum(c[i] is not None for c in C.values()) >= len(C)]
    return {n: [c[i] for i in col] for n, c in C.items() if sum(c[i] is not None for i in col) >= max(least, len(col)/2)}


def parse(nw):
    """Newick to nodes. Text in quotes or square brackets stays in one piece."""
    root = cur = ["", None, []]; stack = []
    for t in re.findall(r"'[^']*'|\[[^\]]*\]|[(),;]|:\s*[^(),;:\['\s]+|[^(),;:\['\s]+", nw.strip()):
        if t == "(": stack.append(cur); n = ["", None, []]; cur[2].append(n); cur = n
        elif t == ",": n = ["", None, []]; stack[-1][2].append(n); cur = n
        elif t == ")": cur = stack.pop()
        elif t == ";": break
        elif t[0] == ":": cur[1] = float(t[1:])
        else: cur[0] += t.strip("'")
    return root


def newick(t, length=True, label=lambda n: n[0] if not n[2] else ""):
    s = "(" + ",".join(newick(c, length, label) for c in t[2]) + ")" if t[2] else ""
    return s + label(t) + (f":{t[1]:.6g}" if length and t[1] is not None else "")


def tips(t): return [t[0]] if not t[2] else [x for c in t[2] for x in tips(c)]


def nodes(t):
    """All nodes, a parent before its children, in the order of the opening brackets."""
    yield t
    for c in t[2]: yield from nodes(c)


def prune(t, keep):
    """The tree of the wanted tips only, lengths added up; None if there are none."""
    if not t[2]: return [t[0], t[1], []] if t[0] in keep else None
    ch = [c for c in (prune(c, keep) for c in t[2]) if c]
    if not ch: return None
    if len(ch) == 1: return [ch[0][0], (ch[0][1] or 0) + (t[1] or 0), ch[0][2]]
    return [t[0], t[1], ch]


def reroot(t, out):
    """Root between one tip and the rest. What is written at a node (support) belongs to the branch above it and moves along."""
    adj, name = {}, {}
    def walk(n, up):
        i = len(name); name[i] = n[0] if not n[2] else ""; adj[i] = []
        if up is not None: e = (n[1] or 0, n[0] if n[2] else ""); adj[i].append((up, *e)); adj[up].append((i, *e))
        for c in n[2]: walk(c, i)
    walk(t, None)
    if len(adj[0]) == 2:                                                     # a root with two branches is only a point on one branch
        (a, d1, l1), (b, d2, l2) = adj.pop(0)
        for x, y in ((a, b), (b, a)): adj[x] = [(y, d1 + d2, l1 or l2) if z[0] == 0 else z for z in adj[x]]
    def down(i, up, d, l):
        ch = [down(j, i, dj, lj) for j, dj, lj in adj[i] if j != up]
        return [l if ch else name[i], d, ch]
    o = next(i for i, n in name.items() if n == out); j, d, l = adj[o][0]
    return ["", None, [[out, d/2, []], down(j, o, d/2, "")]]


def order(t):
    """The same tree with the smaller branch first, so that equal trees read the same."""
    ch = sorted((order(c) for c in t[2]), key=lambda c: (len(tips(c)), sorted(tips(c))))
    return [t[0], t[1], ch]


def distances(t):
    """Path lengths between all tips."""
    out = []
    def walk(n):
        if not n[2]: return [(n[0], 0.0)]
        groups = [[(x, d + (c[1] or 0)) for x, d in walk(c)] for c in n[2]]
        for i, g in enumerate(groups):
            for h in groups[i+1:]: out.extend((min(a, b), max(a, b), d + e) for a, d in g for b, e in h)
        return [z for g in groups for z in g]
    walk(t)
    return out


def table(t):
    """Rows for drawing: number, parent, name, length, height on the page, the node. Tips are numbered first, then every opening bracket."""
    n, tip, inner, out = len(tips(t)), 0, len(tips(t)), []
    def walk(x, up):
        nonlocal tip, inner
        if x[2]:
            inner += 1; k = inner; row = [k, up, "", x[1] or 0, 0, x]; out.append(row); ys = [walk(c, k) for c in x[2]]; row[4] = sum(ys)/len(ys)
        else: tip += 1; k = tip; row = [k, up, x[0], x[1] or 0, tip, x]; out.append(row)
        return row[4]
    walk(t, 0)
    return out


def drawing(t, label=lambda n: ""):
    """The tree in plain text, for the log."""
    L = []
    def walk(n, pre, last, top):
        here = "" if top else pre + ("`-- " if last else "|-- ")
        L.append(here + (n[0] if not n[2] else "+ " + label(n)).rstrip())
        for i, c in enumerate(n[2]): walk(c, pre if top else pre + ("    " if last else "|   "), i == len(n[2]) - 1, False)
    walk(t, "", True, True)
    return "\n".join("  " + x for x in L)
