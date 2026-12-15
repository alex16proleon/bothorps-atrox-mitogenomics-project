#!/usr/bin/env python3
import re
from pathlib import Path

NWK_PATH = Path("results/comparative_15mito/iqtree/15mito_nt_part.treefile")
OUT_DIR  = Path("results/comparative_15mito/metrics")

class Node:
    def __init__(self, name="", length=0.0):
        self.name = name
        self.length = length
        self.orig_length = length
        self.children = []
        self.x = 0.0
        self.y = 0.0
        self.truncated = False

def parse_nwk(s):
    s = s.strip().rstrip(";")
    tokens = re.findall(r'\(|\)|,|[^(),]+', s)
    stack = [Node()]
    for tok in tokens:
        if tok == "(":
            ch = Node(); stack[-1].children.append(ch); stack.append(ch)
        elif tok == ",":
            stack.pop(); ch = Node(); stack[-1].children.append(ch); stack.append(ch)
        elif tok == ")":
            stack.pop()
        else:
            if ":" in tok:
                nm, ln = tok.split(":", 1)
                stack[-1].name = nm.strip()
                stack[-1].length = float(ln)
                stack[-1].orig_length = float(ln)
            else:
                stack[-1].name = tok.strip()
    return stack[0]

root = parse_nwk(NWK_PATH.read_text())
boa = [c for c in root.children if c.name == "Boa_constrictor"][0]
others = [c for c in root.children if c.name != "Boa_constrictor"]

# Convertir trifurcacion basal en raiz bifurcada conservando escala real en Crotalinae
crot = Node(name="", length=0.03)
crot.children = others
boa.truncated = True
boa.length = 0.31   # truncado visualmente desde 1.1097 subst/sitio
new_root = Node(name="root", length=0.0)
new_root.children = [crot, boa]

tips = []
def get_tips(nd):
    if not nd.children: tips.append(nd)
    else:
        for ch in nd.children: get_tips(ch)
get_tips(new_root)

for i, t in enumerate(tips):
    t.y = float(len(tips) - i)

def layout(nd, cx):
    nd.x = cx + nd.length
    if nd.children:
        for ch in nd.children: layout(ch, nd.x)
        nd.y = sum(ch.y for ch in nd.children) / len(nd.children)
layout(new_root, 0.0)

edges, nodes = [], []
def collect(nd, parent=None):
    is_tip = len(nd.children) == 0
    nodes.append((nd.name, nd.x, nd.y, is_tip, nd.truncated, nd.orig_length))
    if parent is not None:
        # Rama horizontal (parent.x -> nd.x en nd.y) y conector vertical (parent.y -> nd.y en parent.x)
        edges.append((parent.x, nd.x, nd.y, nd.y, "horiz", nd.truncated))
        edges.append((parent.x, parent.x, parent.y, nd.y, "vert", False))
    for ch in nd.children:
        collect(ch, nd)
collect(new_root)

with open(OUT_DIR / "07_tree_edges.tsv", "w") as f:
    f.write("x\txend\ty\tyend\ttype\ttruncated\n")
    for e in edges:
        f.write(f"{e[0]:.6f}\t{e[1]:.6f}\t{e[2]:.4f}\t{e[3]:.4f}\t{e[4]}\t{int(e[5])}\n")

with open(OUT_DIR / "07_tree_nodes.tsv", "w") as f:
    f.write("label\tx\ty\tis_tip\ttruncated\torig_length\n")
    for n in nodes:
        f.write(f"{n[0]}\t{n[1]:.6f}\t{n[2]:.4f}\t{int(n[3])}\t{int(n[4])}\t{n[5]:.6f}\n")

print(f"[OK] Geometria del arbol exportada ({len(tips)} taxones) en {OUT_DIR}/07_tree_*.tsv")
