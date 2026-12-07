import numpy as np
nu=np.linspace(2,12,200001)
W=(0.54*np.sinc(nu)+0.23*(np.sinc(nu-1)+np.sinc(nu+1)))/0.54
for a in range(2,10):
    m=(nu>a)&(nu<a+1); i=np.argmax(abs(W[m])); print(a, nu[m][i], 20*np.log10(abs(W[m][i])))
print(0.5858*1000/0.8859, 0.5858*1000/0.8857)
