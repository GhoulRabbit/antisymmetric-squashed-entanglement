"""Finite matrix checks for the antisymmetric extension formulas (Python 3, NumPy).

The tests use the unnormalised trace. They do not numerically optimise squashed
entanglement or certify the dimension-independent estimates in the paper.
"""
import itertools as it
import math
import numpy as np

def check(x, y=0, tol=2e-9):
    err = float(np.max(np.abs(x-y)))
    if not err < tol:
        raise AssertionError(err)

def star(a):
    return a.conj().T

def spectral(a, f):
    w, v = np.linalg.eigh(a)
    return (v*f(w)) @ star(v)

def entropy(a):
    w = np.linalg.eigvalsh(a)
    w = w[w>1.e-12]
    return -float(w @ np.log(w))

def marginal(psi, keep):
    other = [i for i in range(psi.ndim) if i not in keep]
    M = psi.transpose(list(keep)+other).reshape(math.prod(psi.shape[i] for i in keep), -1)
    return M@star(M)

def filters(d, n):
    I = np.eye(d*d*n)
    F = I.reshape(d,d,n,-1).swapaxes(0,1).reshape(I.shape)
    x = d/(d+2)
    return F, x*(I-2*F/d)

def on_A(T, d, n):
    return np.kron(np.eye(d), T).reshape(d,d,n,d,d,n).transpose(1,0,2,4,3,5).reshape(d*d*n,-1)

def compare(d, n, f, rng):
    psi = rng.standard_normal((d,d,n,f))+1j*rng.standard_normal((d,d,n,f))
    psi -= psi.swapaxes(0,1).copy()
    psi /= np.linalg.norm(psi)
    Y, R, S, Z, w = [marginal(psi, keep) for keep in [(0,2),(2,),(3,),(0,3),(0,1,2)]]
    F, Q = filters(d, n)
    x = d/(d+2)
    Y1 = on_A(Y, d, n)
    check(np.trace((Q@Y1@Q).reshape(d,d*n,d,d*n), axis1=0, axis2=2), x**2*np.kron(np.eye(d),R))
    # Evaluate the resolvents on the two Schmidt cuts separately.
    v = psi.transpose(1,2,0,3).reshape(d*n,d*f)
    u = psi.reshape(d*d*n,f)
    P = spectral(w, lambda a: (a>1.e-11).astype(float))
    s,H = np.linalg.eigh(S)
    a,U = np.linalg.eigh(Y1)
    r,V = np.linalg.eigh(np.kron(np.eye(d),R))
    b,W = np.linalg.eigh(Z)
    ss = s.clip(1.e-12)
    bb = b.clip(1.e-12)
    D = a[:,None]/ss
    N = x**2*r[:,None]/bb
    p = star(U)@u@H.conj()
    q = star(V)@v@W.conj()
    logdiff = (np.abs(q)**2*np.log(N)).sum()-(np.abs(p)**2*np.log(D.clip(1.e-12))).sum()
    check(logdiff, 2*entropy(Y)-entropy(R)-entropy(S)+2*math.log(x))
    for t in (.04,.7,3.0):
        ut = U@(p/(D+t))@H.T
        vt = V@(q/(N+t))@W.T
        L = vt@np.linalg.pinv(v)
        Lv = np.kron(np.eye(d),L)
        vt = vt.reshape(d,n,d,f).transpose(2,0,1,3).reshape(u.shape)
        z = ut-Q@vt
        slack = (np.abs(star(U)@z@H.conj())**2*(D+t)).sum()
        slack += t*(np.linalg.norm(vt)**2-np.linalg.norm(Q@vt)**2)
        B = Q@Lv@(np.eye(len(P))-P)
        slack += np.trace(star(B)@Y1@B).real
        diff = np.vdot(u,ut-vt)
        check(diff, slack)
        if diff.real < -1.e-10 or np.linalg.norm(ut+F@vt)**2*t > 9*diff.real+1.e-8:
            raise AssertionError("resolvent bound")
    print(f"d={d}, n={n}, f={f}: filter identity, entropy defect, three remainders")

def annihilation(d, k):
    source = list(it.combinations(range(d),k))
    target = list(it.combinations(range(d),k-1))
    c = np.zeros((d,len(target),len(source)))
    for j,I in enumerate(source):
        for l,i in enumerate(I):
            c[i,target.index(I[:l]+I[l+1:]),j] = (-1)**l
    return c

def exterior(d):
    m = d//2+1
    k = m-2
    n = math.comb(d,k)
    c = annihilation(d,k+1)
    V = c.reshape(d*n,-1)/math.sqrt(k+1)
    check(V.T@V,np.eye(V.shape[1]))
    A = n*(V@V.T)/V.shape[1]
    F,Q = filters(d,n)
    A1, A2 = on_A(A,d,n), np.kron(np.eye(d),A)
    K = A1@Q@A2
    check(K@F,-K)
    check(F@K,-K)
    blocks = A.reshape(d,n,d,n).transpose(0,2,1,3)
    check(sum(blocks[i,i] for i in range(d)),np.eye(n))
    L = blocks*m
    if k:
        b = annihilation(d,k)
        for i,j in it.product(range(d),repeat=2):
            check(L[i,j],int(i==j)*np.eye(n)-b[j].T@b[i])
    for i,j,l,h in it.product(range(d),repeat=4):
        check(L[i,j]@L[l,h]-L[l,h]@L[i,j],int(j==l)*L[i,h]-int(i==h)*L[l,j])
    # Gram matrix of restriction to m-1 particles, minus the raising Gram matrix.
    def down(j):
        return sum(np.kron(C,C) for C in annihilation(d,j))
    D = down(m)
    gram = D.T@D
    if m<d:
        U = down(m+1)
        gram -= U@U.T
    check(gram,(2*m-d)*np.eye(len(gram)))
    print(f"d={d}, m={m}: exterior model, block relations, marginal injectivity")

if __name__=="__main__":
    rng = np.random.default_rng(20261225)
    for dims in [(2,2,2),(3,3,2),(4,2,4),(5,3,4)]:
        compare(*dims,rng)
    for d in (2,4,6):
        exterior(d)
    print("All matrix checks passed.")
