"""Cross-check Buckygen graphs and report exact point-group counts by size.
Usage from the audit working directory: python check.py 240 144 /path/to/MP_Studio
"""
import sys,csv,subprocess,re,os
from pathlib import Path
from collections import defaultdict, Counter
from concurrent.futures import ThreadPoolExecutor

def by_operations(order, rotations, period, inv, mirrors):
    # Finite subgroups of O(3) occurring for fullerenes.
    improper = rotations != order
    assert rotations*(1+improper)==order
    if rotations==1:
        if not improper:return 'C1'
        return 'Ci' if inv else 'Cs'
    if rotations==60:return 'Ih' if improper else 'I'
    if rotations==12 and period==3:
        if not improper:return 'T'
        return 'Th' if inv else 'Td'
    if rotations==period:
        if not improper:return f'C{period}'
        if not mirrors:return f'S{2*period}'
        return f'C{period}'+('h' if mirrors==1 else 'v')
    assert rotations==2*period
    # Inversion occurs for even n in Dnh, odd n in Dnd.
    suffix=('h' if bool(inv)==(period%2==0) else 'd') if improper else ''
    return f'D{period}'+suffix

def read(part):
    stem=f'{limit//2+2}-{part}-{parts}'
    log=Path('part-'+stem+'.log').read_text()
    assert 'fullerenes generated' in log
    hist=Counter()
    for line in Path('part-'+stem+'.txt').read_text().splitlines():
        n,order,count=map(int,line.split())
        hist[n,order]+=count
    assert sum(hist.values())==int(re.search(r'(\d+) fullerenes generated',log).group(1))
    binfile=f'nontrivial-{stem}.bin'
    assert Path(binfile).stat().st_size==sum(count*(7*(n//2+2)-9) for (n,o),count in hist.items() if o>1)
    results=Counter()
    checked=Counter()
    samples={}
    for (n,o),count in hist.items():
        if o==1:results[n,'C1']=count
    proc=subprocess.run([exe,binfile],text=True,capture_output=True,check=True)
    for line in proc.stdout.splitlines():
        v,o,r,period,inv,mir,s2,s4,s6,s12,count,offset=map(int,line.split())
        n=2*v-4
        g=by_operations(o,r,period,inv,mir)
        h=point_group(o,{2:s2,4:s4,6:s6,12:s12})
        assert g==h,(line,g,h)
        checked[n,o]+=count
        results[n,g]+=count
        samples.setdefault((n,g),(binfile,offset))
    assert checked==Counter({k:c for k,c in hist.items() if k[1]>1})
    return results,samples

if __name__=='__main__':
    limit,parts=map(int,sys.argv[1:3])
    sys.path.insert(0,str(Path(sys.argv[3]).resolve()))
    from properties import point_group
    from cage import GROUPS,representatives
    exe=Path('verify.exe' if os.name=='nt' else 'verify').resolve()
    reference={int(n):int(cnt) for n,cnt in re.findall(r'^\s*(\d+)\s+\d+\s*\|\s*(\d+)\s+\d+\s*$',
                              Path('buckygen-1.1/buckygen-guide.txt').read_text(),re.M)}
    data=Counter()
    examples={}
    with ThreadPoolExecutor(4) as pool:
        for res,sample in pool.map(read,range(parts)):
            data.update(res)
            examples.update(sample)
    assert all(g in GROUPS for n,g in data)
    with open(f'groups-to-{limit}.csv','w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['N','graphs','groups','absent_from_v04','extra_in_v04',*GROUPS])
        for n in range(20,limit+1,2):
            counts={g:data[n,g] for g in GROUPS if data[n,g]}
            total=sum(counts.values())
            assert total==reference[n],(n,total,reference[n])
            if n==22:continue
            local=set(representatives(n))
            missing=sorted(set(counts)-local)
            extra=sorted(local-set(counts))
            if missing or extra:print(n,'missing',missing,'extra',extra)
            writer.writerow([n,total,len(counts),' '.join(missing),' '.join(extra),*[data[n,g] for g in GROUPS]])
            if n==limit:print(n,total,len(counts),counts)
    with open(f'samples-{limit}.csv','w',newline='') as stream:
        writer=csv.writer(stream)
        for (n,g),(file,off) in sorted(examples.items()):
            writer.writerow([n,g,file,off])
    print("Validated",sum(data.values()),"graphs of which",sum(c for (n,g),c in data.items() if g!='C1'),"nontrivial")
