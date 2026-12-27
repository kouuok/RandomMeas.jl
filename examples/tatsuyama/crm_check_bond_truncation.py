"""図 3.2(c) で χ_p=2 が χ_p=4 を上回る理由の確認(L=8、U=4、開放端、厳密対角化。数秒で終わる)。
切断を「量子ビットごと」(crm_site_resolved.jl と同じ)と「サイトごと」(crm_2d_ed_fid_table.jl と同じ)で行い、
参照状態の期待値と、鎖の中央の切れ目に残った状態の量子数(電子数のずれ dN、2Sz)を比べる。"""
import numpy as np, itertools, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
L=8;U=4.;Ne=4
conf=[sum(1<<i for i in c) for c in itertools.combinations(range(L),Ne)]; idx={c:k for k,c in enumerate(conf)}; D=len(conf)
r,c,v=[],[],[]
for k,s in enumerate(conf):
    for i in range(L-1):
        if (s>>i&1)!=(s>>(i+1)&1): r.append(idx[s^(3<<i)]);c.append(k);v.append(-1.)
T=sp.csr_matrix((v,(r,c)),(D,D)); n=np.array([[s>>i&1 for i in range(L)] for s in conf])
H=sp.kron(T,sp.eye(D))+sp.kron(sp.eye(D),T)+sp.diags(U*(n@n.T).ravel().astype(float))
E,V=eigsh(H.tocsr(),k=1,which='SA'); g=V[:,0].reshape(D,D); print('E',E[0])
# reorder to interleaved (u1 d1 u2 d2 ...) with fermion sign
psi=np.zeros(2**(2*L))
for a,su in enumerate(conf):
    for b,sd in enumerate(conf):
        sg=0
        for i in range(L):
            if sd>>i&1: sg+=bin(su>>(i+1)).count('1')
        q=0
        for i in range(L): q=(q<<2)|((su>>i&1)<<1)|(sd>>i&1)
        psi[q]=(-1)**sg*g[a,b]
N=2*L
def qn(m,nq):  # (dN from half filling, 2Sz)
    b=[(m>>(nq-1-j))&1 for j in range(nq)]
    return sum(b), sum(x*(1 if j%2==0 else -1) for j,x in enumerate(b))
for site in (2,3,4):
    M=psi.reshape(2**(2*site),-1); u,s,_=np.linalg.svd(M,full_matrices=False)
    print('cut after site',site,'(weak bond)' if site%2==0 else '(strong bond)')
    for k in range(9): 
        m=int(np.argmax(abs(u[:,k]))); a,z=qn(m,2*site); print('   p=%.4f dN=%+d 2Sz=%+d'%(s[k]**2,a-site,z))
def trunc(psi,chi,tie=0):
    # canonical (Vidal-type) truncation: right-to-left then left-to-right sweep, sector resolved
    A=[];M=psi.reshape(1,-1); labels=[(0,0)]
    rng=np.random.default_rng(tie)
    for j in range(N-1):
        l=M.shape[0]; M=M.reshape(l*2,-1)
        rl=[(labels[a][0]+b, labels[a][1]+(b if j%2==0 else -b)) for a in range(l) for b in (0,1)]
        cand=[]
        for q in set(rl):
            I=[k for k in range(len(rl)) if rl[k]==q]; u,s,vh=np.linalg.svd(M[I],full_matrices=False)
            for k in range(len(s)):
                if s[k]>1e-9: cand.append((s[k]*(1+1e-6*rng.random()),q,I,u[:,k],s[k],vh[k]))
        cand.sort(key=lambda t:-t[0]); cand=cand[:chi]
        B=np.zeros((l*2,len(cand))); M2=np.zeros((len(cand),M.shape[1])); labels=[]
        for k,(_,q,I,u,s,vh) in enumerate(cand): B[I,k]=u; M2[k]=s*vh; labels.append(q)
        A.append(B.reshape(l,2,-1)); M=M2
        if j==2*4-1: kept=[(a-4,z) for a,z in labels]
    A.append(M.reshape(M.shape[0],2,1))
    x=np.ones((1,1))
    for B in A: x=np.tensordot(x,B,(1,0)).reshape(-1,B.shape[2])
    x=x.ravel(); return x/np.linalg.norm(x),kept
z=[1-2*((np.arange(2**N)>>(N-1-q))&1) for q in range(N)]
ops={'onsite4':z[6]*z[7],'uu 4-5 weak':z[6]*z[8],'uu 3-4 strong':z[4]*z[6],'SzSz 4-5':(z[7]-z[6])*(z[9]-z[8])/16}
def flip(x,i,j): # <S+_i S-_j + h.c.>/... ->SxSx for sites i,j
    ui,di,uj,dj=[N-1-q for q in (2*i,2*i+1,2*j,2*j+1)]
    k=np.arange(2**N); b=lambda q:(k>>q)&1
    m=(b(ui)==0)&(b(di)==1)&(b(uj)==1)&(b(dj)==0); t=k[m]^(1<<ui)^(1<<di)^(1<<uj)^(1<<dj)
    # S+_i=c^u_i c_dn_i local, no string (bilinear) ; same sign for both
    return .5*np.dot(x[t],x[k[m]])
def show(n,x): print(n,'F=%.4f'%(np.dot(x,psi)**2),{k:round(float(np.dot(x*x,o)),4) for k,o in ops.items()},'SxSx45=%.4f'%flip(x,3,4))
show('exact',psi)

def strunc(psi,chi,drop=True):
    # cuts only between lattice sites (4 states per site); degenerate states at the cut are dropped together
    M=psi.reshape(1,-1); A=[]; ks=[]
    for j in range(L-1):
        M=M.reshape(M.shape[0]*4,-1); u,s,vh=np.linalg.svd(M,full_matrices=False); p=s**2; k=min(chi,int((p>1e-16).sum()))
        if drop and k<len(p) and p[k]>1e-14:
            while k>1 and abs(p[k-1]-p[k])<1e-3*p[k-1]: k-=1
        ks.append(k); A.append(u[:,:k].reshape(-1,4,k)); M=s[:k,None]*vh[:k]
    A.append(M.reshape(-1,4,1)); x=np.ones((1,1))
    for B in A: x=np.tensordot(x,B,(1,0)).reshape(-1,B.shape[2])
    x=x.ravel(); return x/np.linalg.norm(x),ks
for chi in (2,4,8):
    x,ks=strunc(psi,chi); show('site-cut chi%d'%chi,x); print('   kept per cut',ks)
print('--- 量子ビットごとの切断')
for chi in (2,4,8):
    x,k=trunc(psi,chi); show('qubit-cut chi%d'%chi,x); print('   kept at 4|5 (dN,2Sz):',k)
