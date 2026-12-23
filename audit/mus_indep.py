# Independent MUS audit, solver A: z3 with an independent encoding (different from the primary solver: uses explicit Bool vars for all cells j=0..L+3,
# column j=1 pinned to driver, rule applied on j=2..L+2). Solver B: independent C DFS existence check (early exit).
import sys, os, itertools, subprocess, time, json
import z3
A=[int(c) for c in '111010011'*4]; C0=[int(c) for c in '000010001'*4]
L=36
X=[[z3.Bool('c_%d_%d'%(t,j)) for j in range(L+4)] for t in range(L+1)]
base=[]
for t in range(L):
    base.append(X[t][1]==z3.BoolVal(A[t]==1))
for t in range(L):
    for j in range(2, L+3):
        base.append(X[t+1][j] == z3.Xor(X[t][j-1], z3.Or(X[t][j], X[t][j+1])))
S=z3.Solver(); S.add(base)
for t in range(L):
    S.add(z3.Implies(z3.Bool('k_%d'%t), X[t][2]==z3.BoolVal(C0[t]==1)))
def z3_unsat(active):
    return S.check(*[z3.Bool('k_%d'%t) for t in active]) == z3.unsat
# C DFS existence (independent implementation partc_indep counts solutions; we only need >0)
# Binary lookup: $PARTC_INDEP if set (used by verify.sh), else ./partc_indep, else audit/partc_indep.
HERE = os.path.dirname(os.path.abspath(__file__))
def _find_partc():
    for cand in (os.environ.get("PARTC_INDEP"), "./partc_indep", os.path.join(HERE, "partc_indep")):
        if cand and os.path.exists(cand):
            return os.path.abspath(cand)
    raise SystemExit("partc_indep binary not found; compile audit/partc_indep.c first")
PARTC = _find_partc()
def dfs_count(active):
    req=''.join(str(C0[t]) if t in active else '.' for t in range(36))
    out=subprocess.run([PARTC,'36',''.join(map(str,A)),req,'exists'],capture_output=True,text=True).stdout.split()
    return int(out[1])
res={}
t0=time.time()
res['full36_count']=dfs_count(set(range(36))); res['full36_z3_unsat']=z3_unsat(range(36))
res['first35_count_L35']=int(subprocess.run([PARTC,'35',''.join(map(str,A)),''.join(map(str,C0[:35]))],capture_output=True,text=True).stdout.split()[1])
# single-drop
sd={}
for i in range(36):
    act=set(range(36))-{i}
    sd[i]={'count':dfs_count(act),'z3':'UNSAT' if z3_unsat(act) else 'SAT'}
res['single_drop']=sd
backbone=[i for i in range(36) if sd[i]['count']>0]
res['backbone']=backbone
print('full36', res['full36_count'], 'first35', res['first35_count_L35'], 'backbone', backbone)
print('single-drop z3 vs DFS consistent:', all((v['count']>0)==(v['z3']=='SAT') for v in sd.values()))
print('single drop counts:', {i:v['count'] for i,v in sd.items() if v['count']>0})
# exhaustive over backbone supersets size 4,5,6 (and check DFS agreement)
bb=set(backbone); rest=[t for t in range(36) if t not in bb]
small={}
disagree=0
for k in range(0,3):
    uns=[]
    for cmb in itertools.combinations(rest,k):
        act=bb|set(cmb)
        u=z3_unsat(act)
        if k<2 and (dfs_count(act)==0)!=u: disagree+=1
        if k==2 and cmb[0] % 8 == 0 and cmb[-1] % 3 == 0 and (dfs_count(act)==0)!=u: disagree+=1
        if u: uns.append(sorted(act))
    small[len(bb)+k]=uns
    print('size',len(bb)+k,'UNSAT supersets of backbone:',len(uns),uns)
res['unsat_by_size']=small; res['dfs_z3_disagreements']=disagree
# minimality of the two size-6 sets
for m in small[6]:
    print(m, 'minimal:', all(not z3_unsat(set(m)-{t}) for t in m), 'required values:', {t:C0[t] for t in m})
# Also: is there ANY unsat subset of size <=5 at all (not necessarily containing backbone)? implied by backbone argument; test directly for sizes<=3 and random
# direct check: all subsets of size <=3 UNSAT? 
found=[]
for k in (1,2,3):
    for cmb in itertools.combinations(range(36),k):
        if z3_unsat(cmb): found.append(cmb)
print('UNSAT subsets of size<=3 (any, brute z3):', found)
# archive reduction
red=set(range(36))-{27,29,30,31,32,33,34}
print('drop {27,29..34}: count', dfs_count(red), ' drop also 28: count', dfs_count(red-{28}))
# indexing sanity: shift labels? check constraint time range
res['elapsed']=time.time()-t0
json.dump(res, open('mus_indep_results.json','w'), indent=1, default=str)
print('elapsed %.1fs'%res['elapsed'])
