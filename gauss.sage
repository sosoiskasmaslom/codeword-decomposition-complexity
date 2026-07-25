
from random import randint

# Возвращает рандомную матрицу
def matr(r, n):
    return Matrix(GF(2), [
        [
            randint(0, 1) for _ in range(n)
        ] for i in range(r)
    ])

def main():
    r, n, t = 5, 10, 3

    H = matr(r, n)
    S = vector(GF(2), [
        randint(0, 1) for _ in range(r)
    ])

    M = H.augment(S).rref()
    e = zero_vector(GF(2), n)
    p = sum(M.column(-1))

    if t == p:
        for i in range(r):
            e[i] = M.column(-1)[i]

    print(M, end="\n"*2)
    print(e, end="\n"*2)
    print(e * H.transpose() == S)

main()
