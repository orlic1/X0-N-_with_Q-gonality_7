# list from X0N_Ogg.txt
L = [ 201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215, 216, 217, 218, 219, 221, 222, 223, 224, 225, 226, 227, 228, 229, 232, 233, 234, 235, 236, 237, 239, 240, 241, 242, 243, 244, 245, 246, 247, 248, 249, 251, 253, 254, 256, 257, 259, 261, 262, 263, 265, 267, 269, 270, 271, 275, 277, 281, 283, 287, 289, 293, 295, 299, 301, 305, 307, 311, 313, 317, 319, 323, 331, 337, 343, 347, 349, 353, 359, 361, 367, 373, 379, 383, 389 ]

L1 = []

for N in L:
    p = 2
    while N % p == 0:
        p = next_prime(p)

    q = next_prime(p)
    while N % q == 0:
        q = next_prime(q)

    r = next_prime(q)
    while N % r == 0:
        r = next_prime(r)

    M = ModularSymbols(N)
    S = M.cuspidal_subspace()
    A = S.abelian_variety()
    g = S.dimension()//2

    ZZpoly = PolynomialRing(ZZ,'x')
    X = ZZpoly.gens()[(0)]

    Tp = A.hecke_polynomial(p)
    fp = ZZpoly(x**Tp.degree()*Tp(x+p/x))

    Tq = A.hecke_polynomial(q)
    fq = ZZpoly(x**Tq.degree()*Tq(x+q/x))

    Tr = A.hecke_polynomial(r)
    fr = ZZpoly(x**Tr.degree()*Tr(x+r/x))

    if (p**2+1-(matrix.companion(fp)**2).trace() <= 7*(p**2+1)) and (q**2+1-(matrix.companion(fq)**2).trace() <= 7*(q**2+1)) and (r**2+1-(matrix.companion(fr)**2).trace() <= 7*(r**2+1)):
        L1.append(N)
        print(N, p, q, r, p**2+1-(matrix.companion(fp)**2).trace(),7*(p**2+1), q**2+1-(matrix.companion(fq)**2).trace(),7*(q**2+1), r**2+1-(matrix.companion(fr)**2).trace(),7*(r**2+1))

print(len(L1),L1)

# 57 [201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 215, 216, 217, 218, 219, 221, 222, 223, 227, 228, 229, 232, 233, 235, 239, 240, 241, 243, 244, 245, 247, 251, 253, 257, 259, 263, 267, 269, 271, 275, 277, 281, 283, 287, 289, 293, 295, 299, 307, 311, 313, 317, 337, 359]

# remaining: [201, 202, 204, 208, 210, 212, 216, 217, 218, 219, 222, 228, 232, 233, 235, 240, 243, 244, 245, 247, 253, 259, 267, 275, 277, 283, 289, 293, 295, 307, 313, 317, 337]
