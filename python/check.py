import numpy as np
np.set_printoptions(linewidth=170)

A = np.load("A.npy")
Q = np.load("Q.npy")

D = np.diag(np.diag(A))
L = A - D + np.eye(len(A))
L[np.isnan(L)] = 0

H = Q.T @ L @ D @ L.T @ Q

E, U = np.linalg.eigh(H)

x = np.ones(len(A))
y = H @ x
z = np.linalg.solve(H, y)

print("A:")
print(A)

print("Q:")
print(Q)

print("D:")
print(D)

print("L:")
print(L)

print("H:")
print(H)

print("D:")
print(np.diag(D))

print("E:")
print(E[::-1])

print("x:")
print(x)

print("y:")
print(y)

print("z:")
print(z)
