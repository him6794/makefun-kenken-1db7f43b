import os,sys
I=os.getenv('MAKEFUN_INPUT_DIR') or os.getenv('INPUT_DIR') or '/input'
O=os.getenv('MAKEFUN_OUTPUT_DIR') or os.getenv('OUTPUT_DIR') or '/output'
_ADD_M={}; _MUL_M={}; _SUB0_M={}; _DIV0_M={}; _SUB_M={}; _DIV_M={}; _PROD_SETS={}
def _prod_sets(N):
    ps=_PROD_SETS.get(N)
    if ps is None:
        ps=[{1}]+[set() for _ in range(N)]
        for k in range(1, N+1):
            for v in ps[k-1]:
                for d in range(1, N+1): ps[k].add(v*d)
        _PROD_SETS[N]=ps
    return ps
def solve(N, cages):
    grid=[[0]*N for _ in range(N)]
    row_used=[0]*N; col_used=[0]*N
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
    _cinfo=[[-1]*N for _ in range(N)]
    for _ci,(_cells,_t,_op) in enumerate(cages):
        for _r,_c in _cells: _cinfo[_r][_c]=(_ci,_t,_op)
    def search():
        _FULL=FULL; _bc=int.bit_count; _ru=row_used; _cu=col_used; _g=grid
        _ci=_cinfo; _cc=ccnt; _cs=csum; _cp=cprod; _cf=cfirst; _sz=csize
        _am=_ADD_M; _mm=_MUL_M; _s0=_SUB0_M; _d0=_DIV0_M; _sm=_SUB_M; _dm=_DIV_M
        best=None; best_mask=0; best_cnt=1<<30
        cage_feas=[None]*len(cages)
        for r in range(N):
            for c in range(N):
                if _g[r][c]==0:
                    avail=_FULL & ~(_ru[r]|_cu[c])
                    if not avail: return False
                    ci,target,op=_ci[r][c]
                    feas=cage_feas[ci]
                    if feas is not None:
                        m=avail&feas
                        cnt=_bc(m)
                        if not cnt: return False
                        if cnt<best_cnt:
                            best=(r,c); best_mask=m; best_cnt=cnt
                            if cnt==1: break
                        continue
                    cc=_cc[ci]
                    rem=_sz[ci]-cc-1
                    if op is None: feas=_FULL
                    elif op=='+':
                        k=(N, target, _cs[ci], rem)
                        feas=_am.get(k)
                        if feas is None:
                            lo=max(1, target-N*rem-_cs[ci]); hi=min(N, target-_cs[ci])
                            feas=((1<<(hi+1))-2) & ~((1<<lo)-2) if lo<=hi else 0
                            _am[k]=feas
                    elif op=='*':
                        k=(N, target, _cp[ci], rem)
                        feas=_mm.get(k)
                        if feas is None:
                            ps=_prod_sets(N)[rem]
                            feas=0
                            for d in range(1, N+1):
                                pr=_cp[ci]*d
                                if target%pr==0 and target//pr in ps: feas|=1<<d
                            _mm[k]=feas
                    elif op=='-':
                        if cc==0:
                            feas=_s0.get((N, target))
                            if feas is None:
                                feas=0
                                for d in range(1, N+1):
                                    if (1<=d-target<=N) or (d+target<=N): feas|=1<<d
                                _s0[(N, target)]=feas
                        else:
                            k=(N, target, _cf[ci])
                            feas=_sm.get(k)
                            if feas is None:
                                f=_cf[ci]; feas=0
                                if 1<=f-target<=N: feas|=1<<(f-target)
                                if 1<=f+target<=N: feas|=1<<(f+target)
                                _sm[k]=feas
                    elif op=='/':
                        if cc==0:
                            feas=_d0.get((N, target))
                            if feas is None:
                                feas=0
                                for d in range(1, N+1):
                                    if (d%target==0 and 1<=d//target<=N) or (1<=d*target<=N): feas|=1<<d
                                _d0[(N, target)]=feas
                        else:
                            k=(N, target, _cf[ci])
                            feas=_dm.get(k)
                            if feas is None:
                                f=_cf[ci]; feas=0
                                if f%target==0 and 1<=f//target<=N: feas|=1<<(f//target)
                                if 1<=f*target<=N: feas|=1<<(f*target)
                                _dm[k]=feas
                    else: feas=_FULL
                    cage_feas[ci]=feas
                    m=avail&feas
                    cnt=_bc(m)
                    if not cnt: return False
                    if cnt<best_cnt:
                        best=(r,c); best_mask=m; best_cnt=cnt
                        if cnt==1: break
            if best is not None and best_cnt==1: break
        if best is None: return True
        r,c=best; ci=_cinfo[r][c][0]
        first_cell=ccnt[ci]==0
        _m=best_mask
        if _cinfo[r][c][2] in ('-','/','*'):
            # Descending digit order for - / * cages: take highest bit first.
            while _m:
                d=_m.bit_length()-1; _m&=~(1<<d)
                _g[r][c]=d; _ru[r]|=1<<d; _cu[c]|=1<<d
                if first_cell: cfirst[ci]=d
                ccnt[ci]+=1; csum[ci]+=d; cprod[ci]*=d
                if search(): return True
                ccnt[ci]-=1; csum[ci]-=d; cprod[ci]//=d
                if first_cell: cfirst[ci]=0
                _g[r][c]=0; _ru[r]&=~(1<<d); _cu[c]&=~(1<<d)
            return False
        while _m:
            _b=_m & -_m; _m^=_b; d=_b.bit_length()-1
            _g[r][c]=d; _ru[r]|=1<<d; _cu[c]|=1<<d
            if first_cell: cfirst[ci]=d
            ccnt[ci]+=1; csum[ci]+=d; cprod[ci]*=d
            if search(): return True
            ccnt[ci]-=1; csum[ci]-=d; cprod[ci]//=d
            if first_cell: cfirst[ci]=0
            _g[r][c]=0; _ru[r]&=~(1<<d); _cu[c]&=~(1<<d)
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
