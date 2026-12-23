import os,sys
I=os.getenv('MAKEFUN_INPUT_DIR') or os.getenv('INPUT_DIR') or '/input'
O=os.getenv('MAKEFUN_OUTPUT_DIR') or os.getenv('OUTPUT_DIR') or '/output'
def cage_ok(cage, grid, N, override=None):
    cells, target, op = cage
    vals=[]
    for r,c in cells:
        v=override[2] if override and (r,c)==(override[0],override[1]) else grid[r][c]
        if v: vals.append(v)
    if len(vals)==len(cells):
        if op is None: return len(vals)==1 and vals[0]==target
        if op=='+': return sum(vals)==target
        if op=='*':
            p=1
            for v in vals: p*=v
            return p==target
        if op=='-': return abs(vals[0]-vals[1])==target
        if op=='/': return max(vals)%min(vals)==0 and max(vals)//min(vals)==target
        return False
    rem=len(cells)-len(vals)
    if op is None: return True
    if op=='+':
        s=sum(vals)
        return s<=target<=s+N*rem
    if op=='*':
        p=1
        for v in vals: p*=v
        return target%p==0 and (target//p)<=N**rem
    if op in ('-','/'):
        if not vals: return True
        a=vals[0]
        if op=='-':
            return any((a-target>=1 and a-target<=N) or (a+target<=N) for _ in [0])
        return any((a%target==0 and 1<=a//target<=N) or (1<=a*target<=N) for _ in [0])
    return True
def solve(N, cages):
    grid=[[0]*N for _ in range(N)]
    row_used=[0]*N; col_used=[0]*N
    cell_cage={}
    for ci,(cells,_,_) in enumerate(cages):
        for cell in cells: cell_cage[cell]=ci
    for cells,target,op in cages:
        if op is None:
            r,c=cells[0]; grid[r][c]=target
            row_used[r]|=1<<target; col_used[c]|=1<<target
    def candidates(r,c):
        used=row_used[r]|col_used[c]
        cage=cages[cell_cage[(r,c)]]
        return [d for d in range(1,N+1) if not (used>>d)&1 and cage_ok(cage, grid, N, (r,c,d)) ]
    def search():
        # MRV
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
        r,c=best
        for d in best_cands:
            grid[r][c]=d; row_used[r]|=1<<d; col_used[c]|=1<<d
            if cage_ok(cages[cell_cage[(r,c)]], grid, N) and search(): return True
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
