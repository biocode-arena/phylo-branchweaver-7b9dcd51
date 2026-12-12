import json, re, sys
import numpy as np
from scipy.linalg import expm

fasta, tree, model = sys.argv[1:]
m = json.load(open(model))['models'][0]
pi = np.array(m['pi']); k = len(pi)
q = np.array(m['ex']).reshape(k,k) * pi[None,:]
np.fill_diagonal(q, 0)
np.fill_diagonal(q, -q.sum(axis=1))
q /= -np.dot(pi, q.diagonal())
rates = m['rates']
seqs={}
for block in open(fasta).read().split('>')[1:]:
    lines=block.splitlines(); seqs[lines[0]]=''.join(lines[1:]).upper()
L=len(next(iter(seqs.values())))
alphabet='ACGT' if k==4 else 'ARNDCQEGHILKMFPSTWYV'
tokens=re.findall(r"'(?:[^']|'')*'|[^\s():,;]+|[():,;]",open(tree).read())
pos=0
def read():
    global pos
    if tokens[pos]=='(':
        pos+=1; children=[]
        while True:
            children.append(read()); sep=tokens[pos];pos+=1
            if sep==')': break
            assert sep==','
        if tokens[pos] not in ':,);': pos+=1
        out=np.ones((4,L,k))
        for raw,length in children:
            for r,rate in enumerate(rates):
                out[r] *= raw[r] @ expm(q*length*rate).T
    else:
        name=tokens[pos];pos+=1
        if name.startswith("'"): name=name[1:-1].replace("''", "'")
        states=np.array([alphabet.find(c) for c in seqs[name]])
        obs=(states[:,None] == np.arange(k)[None,:]) | (states[:,None]<0)
        out=np.broadcast_to(obs,(4,L,k)).astype(float)
    length=0
    if tokens[pos]==':': length=float(tokens[pos+1]);pos+=2
    return out,length
raw,_=read()
site=(raw@pi).mean(axis=0)
print('Independent scipy logL',np.log(site).sum(),'min site likelihood',site.min())
