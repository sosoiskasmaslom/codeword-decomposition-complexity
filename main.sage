
from random import randint

# Возвращает рандомную матрицу
def matr(r, n):
    return Matrix(GF(2), [
        [
            randint(0, 1)
            for _ in range(n)
        ]
        for i in range(r)
    ])

def main():
    r, n, t = 5, 10, 3

    H = matr(r, n)
    S = vector(GF(2), [
        randint(0, 1)
        for _ in range(r)
    ])

    #H = Matrix(GF(2), [
    #    [1, 0, 1, 1, 0],
    #    [0, 1, 0, 1, 0],
    #    [1, 1, 0, 1, 0],
    #])
    #S = vector(GF(2), [
    #    1, 0, 1
    #])

    M = H.augment(S).rref()
    e = vector(GF(2), range(n))

    if sum(M.column(-1)) == t:
        for i in list(M.column(-1)):
            e[i] = 1

    print(e * H.transpose() == S)

main()
