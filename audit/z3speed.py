import sys, time, itertools
import z3
A=[int(c) for c in '111010011'*4]; C0=[int(c) for c in '000010001'*4]
L=36
X=[[z3.Bool('c_%d_%d'%(t,j)) for j in range(L+4)] for t in range(L+1)]
base=[]
for t in range(L): base.append(X[t][1]==z3.BoolVal(A[t]==1))
for t in range(L):
    for j in range(2, L+3):
        base.append(X[t+1][j] == z3.Xor(X[t][j-1], z3.Or(X[t][j], X[t][j+1])))
S=z3.Solver(); S.add(base)
ks=[z3.Bool('k_%d'%t) for t in range(L)]
for t in range(L): S.add(z3.Implies(ks[t], X[t][2]==z3.BoolVal(C0[t]==1)))
def unsat(act):
    return S.check(*[ks[t] for t in act]) == z3.unsat
bb={10,19,28,35}; rest=[t for t in range(36) if t not in bb]
t0=time.time(); n=0; uns=[]
for cmb in itertools.combinations(rest,2):
    n+=1
    if unsat(bb|set(cmb)): uns.append(sorted(bb|set(cmb)))
    if time.time()-t0>40: print('slow, stopped at',n); break
print('checked',n,'of 496, unsat',uns,'time %.1f'%(time.time()-t0))
print('--- full enumeration checks')
# backbone via single drop
back=[i for i in range(36) if not unsat(set(range(36))-{i})]
print('backbone (single removal -> SAT):', back)
for k in (0,1):
    u=[sorted(bb|set(c)) for c in itertools.combinations(rest,k) if unsat(bb|set(c))]
    print('size',4+k,'unsat supersets of backbone:',u)
for m in uns:
    print(m,'UNSAT',unsat(m),'minimal',all(not unsat(set(m)-{x}) for x in m),'required',{x:C0[x] for x in m})
# size 7: UNSAT supersets of backbone, and which are MUS (contain no smaller unsat subset)
t0=time.time()
u7=[frozenset(bb|set(c)) for c in itertools.combinations(rest,3) if unsat(bb|set(c))]
m6=[frozenset(m) for m in uns]
mus7=[sorted(s) for s in u7 if not any(m<s for m in m6)]
print('size7 UNSAT supersets:',len(u7),'of',len(list(itertools.combinations(rest,3))),'; size-7 MUS:',len(mus7), mus7, '%.1fs'%(time.time()-t0))
# any UNSAT subset of size<=5 not containing backbone? impossible if backbone in every MUS; verify directly for sizes<=4 brute
bad=[]
for k in (1,2,3,4):
    for c in itertools.combinations(range(36),k):
        if unsat(c): bad.append(c)
print('UNSAT subsets size<=4 anywhere:',bad)
# size 5 brute force all C(36,5)=376992 too many? try with timeout
t0=time.time(); bad5=[]; n=0
for c in itertools.combinations(range(36),5):
    n+=1
    if unsat(c): bad5.append(c)
print('UNSAT subsets size 5 anywhere:',bad5,'checked',n,'%.1fs'%(time.time()-t0))
red=set(range(36))-{27,29,30,31,32,33,34}
print('archive reduction drop{27,29..34} unsat:',unsat(red),' drop also 28 unsat:',unsat(red-{28}))
print('first35 unsat?', unsat(range(35)), ' full36 unsat?', unsat(range(36)))
