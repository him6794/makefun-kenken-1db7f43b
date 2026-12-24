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
    FULL=(1<<(N+1))-2
    # Digit-feasibility masks (bit d set iff digit d can be placed in this
    # cage state). Cached per (op, target, incremental state, rem).
    _add_m={}; _mul_m={}; _sub0_m={}; _div0_m={}; _sub_m={}; _div_m={}
    def _mask_add(target, cs, rem):
        k=(target, cs, rem)
        m=_add_m.get(k)
        if m is None:
            m=0
            for d in range(1, N+1):
                if cs+d<=target<=cs+d+N*rem: m|=1<<d
            _add_m[k]=m
        return m
    def _mask_mul(target, cp, rem):
        k=(target, cp, rem)
        m=_mul_m.get(k)
        if m is None:
            m=0; lim=N**rem
            for d in range(1, N+1):
                p=cp*d
                if target%p==0 and target//p<=lim: m|=1<<d
            _mul_m[k]=m
        return m
    def _mask_sub0(target):
        m=_sub0_m.get(target)
        if m is None:
            m=0
            for d in range(1, N+1):
                if (1<=d-target<=N) or (d+target<=N): m|=1<<d
            _sub0_m[target]=m
        return m
    def _mask_div0(target):
        m=_div0_m.get(target)
        if m is None:
            m=0
            for d in range(1, N+1):
                if (d%target==0 and 1<=d//target<=N) or (1<=d*target<=N): m|=1<<d
            _div0_m[target]=m
        return m
    def _mask_sub(target, first):
        k=(target, first)
        m=_sub_m.get(k)
        if m is None:
            m=0
            for d in range(1, N+1):
                if abs(first-d)==target: m|=1<<d
            _sub_m[k]=m
        return m
    def _mask_div(target, first):
        k=(target, first)
        m=_div_m.get(k)
        if m is None:
            m=0
            for d in range(1, N+1):
                lo=d if d<first else first; hi=first if d<first else d
                if hi%lo==0 and hi//lo==target: m|=1<<d
            _div_m[k]=m
        return m
    _cinfo=[[-1]*N for _ in range(N)]
    for _ci,(_cells,_t,_op) in enumerate(cages):
        for _r,_c in _cells: _cinfo[_r][_c]=(_ci,_t,_op)
    def candidates(r,c):
        avail=FULL & ~(row_used[r]|col_used[c])
        ci,target,op=_cinfo[r][c]
        rem=csize[ci]-ccnt[ci]-1
        if op is None: feas=FULL
        elif op=='+':
            k=(target, csum[ci], rem)
            feas=_add_m.get(k)
            if feas is None:
                feas=0
                for d in range(1, N+1):
                    if csum[ci]+d<=target<=csum[ci]+d+N*rem: feas|=1<<d
                _add_m[k]=feas
        elif op=='*':
            k=(target, cprod[ci], rem)
            feas=_mul_m.get(k)
            if feas is None:
                feas=0; lim=N**rem
                for d in range(1, N+1):
                    p=cprod[ci]*d
                    if target%p==0 and target//p<=lim: feas|=1<<d
                _mul_m[k]=feas
        elif op=='-':
            if ccnt[ci]==0:
                feas=_sub0_m.get(target)
                if feas is None:
                    feas=0
                    for d in range(1, N+1):
                        if (1<=d-target<=N) or (d+target<=N): feas|=1<<d
                    _sub0_m[target]=feas
            else:
                k=(target, cfirst[ci])
                feas=_sub_m.get(k)
                if feas is None:
                    feas=0
                    for d in range(1, N+1):
                        if abs(cfirst[ci]-d)==target: feas|=1<<d
                    _sub_m[k]=feas
        elif op=='/':
            if ccnt[ci]==0:
                feas=_div0_m.get(target)
                if feas is None:
                    feas=0
                    for d in range(1, N+1):
                        if (d%target==0 and 1<=d//target<=N) or (1<=d*target<=N): feas|=1<<d
                    _div0_m[target]=feas
            else:
                k=(target, cfirst[ci])
                feas=_div_m.get(k)
                if feas is None:
                    feas=0
                    for d in range(1, N+1):
                        lo=d if d<cfirst[ci] else cfirst[ci]; hi=cfirst[ci] if d<cfirst[ci] else d
                        if hi%lo==0 and hi//lo==target: feas|=1<<d
                    _div_m[k]=feas
        else: feas=FULL
        return avail&feas
    def search():
        best=None; best_mask=0; best_cnt=1<<30
        for r in range(N):
            for c in range(N):
                if grid[r][c]==0:
                    m=candidates(r,c)
                    cnt=m.bit_count()
                    if not cnt: return False
                    if cnt<best_cnt:
                        best=(r,c); best_mask=m; best_cnt=cnt
                        if cnt==1: break
            if best is not None and best_cnt==1: break
        if best is None: return True
        best_cands=[]
        _m=best_mask
        while _m:
            _b=_m & -_m; _m^=_b; best_cands.append(_b.bit_length()-1)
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
