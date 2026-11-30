import sympy as s
Q=s.Rational; I=s.I
# Two directions, each with a two-dimensional polarization space.
# B[out][in] = scattering amplitude, positive quadrature weights = 1.
B=[[s.Matrix([[Q(1,2),I/3],[0,Q(1,4)]]),s.Matrix([[0,Q(1,3)],[Q(1,4),0]])],
   [s.Matrix([[Q(1,4),0],[I/5,Q(1,3)]]),s.diag(Q(1,5),Q(1,2))]]
A=[s.diag(Q(1,5),Q(1,7)),s.diag(Q(1,6),Q(1,8))]
H=[s.Matrix([[1,I/3],[-I/3,2]]),s.Matrix([[2,Q(1,4)],[Q(1,4),1]])]
R=[A[j]+sum((B[i][j].H*B[i][j] for i in range(2)),s.zeros(2)) for j in range(2)]
C=[s.Matrix([[2,I/2],[-I/2,1]]),s.Matrix([[1,Q(1,3)],[Q(1,3),3]])]
D=[s.simplify(I*(H[i]*C[i]-C[i]*H[i])-(R[i]*C[i]+C[i]*R[i])/2+sum((B[i][j]*C[j]*B[i][j].H for j in range(2)),s.zeros(2))) for i in range(2)]
actual=s.simplify(sum(s.trace(d) for d in D)); expected=s.simplify(-sum(s.trace(A[j]*C[j]) for j in range(2)))
assert actual==expected
assert all(c.is_positive_definite for c in C)
# Same incident total radiance, different polarization gives different outgoing radiance.
P=s.diag(1,0); X=s.diag(1,0); Y=s.diag(0,1)
assert s.trace(X)==s.trace(Y)==1
assert s.trace(P*X*P.H)==1 and s.trace(P*Y*P.H)==0
# Increase scattering in one channel without recomputing extinction: trace balance defect.
B2=[[m.copy() for m in row] for row in B]; B2[0][0]=2*B2[0][0]
extra=s.simplify(sum(s.trace(B2[i][j]*C[j]*B2[i][j].H-B[i][j]*C[j]*B[i][j].H) for i in range(2) for j in range(2)))
assert extra>0
print('trace balance:',actual,expected,'PASS')
print('polarization witness: 1 vs 0 PASS')
print('unmatched scattering gain:',extra,'PASS')
