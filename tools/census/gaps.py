"""Convert missing v0.4 witnesses to one-based face-spiral data, without editing Studio."""
import sys, csv, json
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[2]).resolve()))
from cage import Cage, topology, embed
from spiral import triangulate
from properties import properties

def encoding(dual):
    sizes=list(map(len,dual))
    turns={(i,a):r[j-1] for i,r in enumerate(dual) for j,a in enumerate(r)}
    for flip in range(2):
        for u,v in sorted(turns,key=lambda t:sizes[t[0]]):
            rim=[u,v,turns[v,u]]
            order=rim.copy()
            while len(order)<len(sizes):
                x=turns[rim[-1],rim[0]]
                if x in order:break
                order.append(x)
                if len(order)==len(sizes):
                    tri=triangulate([sizes[i] for i in order])
                    if not tri:break
                    original={tuple(sorted((i,a))) for i,r in enumerate(dual) for a in r}
                    restored={tuple(sorted((order[a],order[b]))) for t in tri for a,b in zip(t,t[1:]+t[:1])}
                    if restored==original:
                        return [i+1 for i,a in enumerate(order) if sizes[a]==5]
                    break
                while len(rim)>2 and turns[rim[0],rim[1]]==x:rim.pop(0)
                while len(rim)>2 and turns[rim[-2],rim[-1]]==x:rim.pop()
                rim.append(x)
        turns={(j,i):x for (i,j),x in turns.items()}
    raise ValueError('No spiral found')

n=int(sys.argv[1])
examples=[]
with open(f'groups-to-{n}.csv') as stream:
    missing={int(row['N']):row['absent_from_v04'].split() for row in csv.DictReader(stream)}
with open(f'samples-{n}.csv') as f:
    for size,group,file,off in csv.reader(f):
        size=int(size)
        if group not in missing[size]:continue
        with open(file,'rb') as binary:
            binary.seek(int(off))
            v,order,proper=binary.read(3)
            dual=binary.read(7*v-12).split(bytes([255]))[:-1]
        p=encoding(dual)
        graph,faces=topology(size,p)
        xy=embed(graph,faces)
        c=Cage(size,0,p,list(graph.edges),faces,xy)
        props=properties(c)
        assert props['point_group']==group and props['group_order']==order
        print(size,group,p)
        examples.append(dict(n=size,pentagon_indices=p,**props))
Path(f'additional-spirals-{n}.json').write_text(json.dumps(examples,indent=2))
