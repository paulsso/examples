import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
ns=512
n=np.arange(ns)
# mid-bin tone at bin 100.5; look at bin 100.5+20.5 = 121
for name,w in (('rect',np.ones(ns)),('hann',0.5-0.5*np.cos(2*np.pi*n/ns))):
    x=np.exp(2j*np.pi*100.5*n/ns)*w
    X=np.abs(np.fft.fft(x)); pk=np.abs(np.sum(w))
    print(name, 20*np.log10(X[121]/pk), 20*np.log10(X[100]/pk))
print(20*np.log10(1/(math.pi*20.5)), 20*np.log10(1/(math.pi*20.5)/(20.5**2-1)))
