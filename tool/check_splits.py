import sys
import re

def parse(path):
    s = open(path).read()
    tok = re.findall(r"'(?:[^']|'')*'|[^\s():,;]+|[():,;]", s)
    pos = 0
    clades = []
    tips = []
    def read():
        nonlocal pos
        if tok[pos] == '(':
            pos += 1
            leaves = set()
            while True:
                leaves |= read()
                sep = tok[pos]
                pos += 1
                if sep == ')': break
                assert sep == ','
            if tok[pos] not in ':,);': pos += 1
            clades.append(leaves)
        else:
            label = tok[pos]
            pos += 1
            if label.startswith("'"): label = label[1:-1].replace("''", "'")
            tips.append(label)
            leaves = {label}
        if tok[pos] == ':': pos += 2
        return leaves
    all_tips = read()
    anchor = min(all_tips)
    splits = set()
    for cl in clades:
        if anchor in cl: cl = all_tips - cl
        if 1 < len(cl) < len(all_tips) - 1: splits.add(frozenset(cl))
    return tips, splits

a, x = parse(sys.argv[1]); b, y = parse(sys.argv[2])
assert sorted(a) == sorted(b)
common = len(x & y)
print(dict(taxa=len(a),true_splits=len(x),predicted_splits=len(y),shared=common,recall=common/len(x),rf=len(x^y)))
