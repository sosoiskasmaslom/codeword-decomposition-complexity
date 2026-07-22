
from random import randint
from itertools import combinations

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

    for cols in combinations(H.columns(),r=int(r)):
        M = Matrix(GF(2), cols).transpose()
        if M.rank() != r or M.det() == 0:
            continue

        synd = (M.inverse() * S)
        if synd.hamming_weight() == t:
            e = vector(GF(2), [
                (H.column(i) in cols)
                for i in range(n)
            ])

            print(e)
            print(e * H.transpose() == S)

main()
