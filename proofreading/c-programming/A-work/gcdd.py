def depth(a,b):
    d=1
    while b: a,b=b,a%b; d+=1
    return d
F=[0,1]
for i in range(100): F.append(F[-1]+F[-2])
print(depth(F[46],F[45]), depth(F[45],F[46]), depth(F[93],F[92]), depth(F[92],F[93]))
