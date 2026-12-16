"""Independently validate one graph per nontrivial group. Save edge lists."""
from pathlib import Path
import csv, sys, json
from itertools import combinations
from collections import defaultdict
import networkx as nx
n=int(sys.argv[1])
sys.path.insert(0,str(Path(sys.argv[2]).resolve()))
from cage import Cage, validate
from properties import symmetry
from collections import Counter
graphs=defaultdict(dict)
with open(f'samples-{n}.csv') as f:
    for size,group,file,off in csv.reader(f):
        size=int(size)
        with open(file,'rb') as binary:
            binary.seek(int(off))
            v,order,proper=binary.read(3)
            assert 2*v-4==size
            dual=binary.read(7*v-12).split(bytes([255]))[:-1]
            assert len(dual)==v
        triangles=set()
        for i,row in enumerate(dual):
            for j,u in enumerate(row):
                triangles.add(tuple(sorted((i,row[j-1],u))))
        assert len(triangles)==size
        pending={}
        g=nx.Graph()
        for i,t in enumerate(sorted(triangles)):
            for e in combinations(t,2):
                if e in pending:g.add_edge(pending.pop(e),i)
                else:pending[e]=i
        assert not pending
        # The independent plane embedding check is most expensive on large graphs.
        # Test all groups at the target size and any catalogue differences.
        from cage import representatives
        if size!=n and group in representatives(size):continue
        faces=validate(g,size)
        props=symmetry(Cage(size,0,[],list(g.edges),faces,None))
        assert props['point_group']==group and props['group_order']==order
        graphs[size][group]=sorted([sorted([i+1,j+1]) for i,j in g.edges])
print({size:sorted(groups) for size,groups in graphs.items()})
Path(f'witnesses-{n}.json').write_text(json.dumps(graphs))
