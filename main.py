import os,sys
I=os.getenv('MAKEFUN_INPUT_DIR') or os.getenv('INPUT_DIR') or '/input'
O=os.getenv('MAKEFUN_OUTPUT_DIR') or os.getenv('OUTPUT_DIR') or '/output'
def solve(N, cages):
    grid=[[0]*N for _ in range(N)]
    row_used=[0]*N; col_used=[0]*N
    cell_cage=[[-1]*N for _ in range(N)]
    for ci,(cells,_,_) in enumerate(cages):
        for r,c in cells: cell_cage[r][c]=ci
    # Pre-fill single-cell cages.
    for cells,target,op in cages:
        if op is None:
            r,c=cells[0]; grid[r][c]=target
            row_used[r]|=1<<target; col_used[c]|=1<<target
    # Incremental cage state.
    csize=[len(cells) for cells,_,_ in cages]
    ccnt=[0]*len(cages); csum=[0]*len(cages); cprod=[1]*len(cages); cfirst=[0]*len(cages)
    def feasible(ci, d, extra_first):
        cells,target,op=cages[ci]
        rem=csize[ci]-ccnt[ci]-1
        if op is None: return True
        if op=='+':
            return csum[ci]+d<=target<=csum[ci]+d+N*rem
        if op=='*':
            p=cprod[ci]*d
            return target%p==0 and (target//p)<=N**rem
        if op=='-':
            if ccnt[ci]==0:
                return (d-target>=1 and d-target<=N) or (d+target<=N)
            return abs(extra_first-d)==target
        if op=='/':
            if ccnt[ci]==0:
                return (d%target==0 and 1<=d//target<=N) or (1<=d*target<=N)
            return max(extra_first,d)%min(extra_first,d)==0 and max(extra_first,d)//min(extra_first,d)==target
        return True
    FULL=(1<<(N+1))-2
    def candidates(r,c):
        avail=FULL & ~(row_used[r]|col_used[c])
        ci=cell_cage[r][c]
        first=cfirst[ci]
        out=[]
        while avail:
            b=avail & -avail; avail^=b
            if feasible(ci,b.bit_length()-1,first): out.append(b.bit_length()-1)
        return out
    def search():
        best=None; best_cands=None
        for r in range(N):
            for c in range(N):
                if grid[r][c]==0:
                    cands=candidates(r,c)
                    if not cands: return False
                    if best_cands is None or len(cands)<len(best_cands):
                        best=(r,c); best_cands=cands
                        if len(cands)==1: break
            if best_cands is not None and len(best_cands)==1: break
        if best is None: return True
        r,c=best; ci=cell_cage[r][c]
        first_cell=ccnt[ci]==0
        for d in best_cands:
            grid[r][c]=d; row_used[r]|=1<<d; col_used[c]|=1<<d
            if first_cell: cfirst[ci]=d
            ccnt[ci]+=1; csum[ci]+=d; cprod[ci]*=d
            if search(): return True
            ccnt[ci]-=1; csum[ci]-=d; cprod[ci]//=d
            if first_cell: cfirst[ci]=0
            grid[r][c]=0; row_used[r]&=~(1<<d); col_used[c]&=~(1<<d)
        return False
    if search(): return grid
    return None
os.makedirs(O,exist_ok=True)
for f in sorted(os.listdir(I)):
    if not f.endswith('.in'): continue
    lines=open(I+'/'+f).read().splitlines()
    idx=1; T=int(lines[0].split()[0]); out=[]
    for _ in range(T):
        N=int(lines[idx].split()[0]); idx+=1
        cages=[]; covered=0
        while covered<N*N:
            parts=lines[idx].split(); idx+=1
            target=int(parts[0]); pos=1; op=None
            if parts[1] in '+-*/': op=parts[1]; pos=2
            cells=[(int(parts[i]),int(parts[i+1])) for i in range(pos,len(parts),2)]
            cages.append((cells,target,op)); covered+=len(cells)
        sol=solve(N,cages)
        for row in sol: out.append(' '.join(map(str,row)))
    open(O+'/'+f[:-3]+'.out','w').write('\n'.join(out)+'\n')
