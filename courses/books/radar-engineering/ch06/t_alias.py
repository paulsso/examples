import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
from scipy import special
B=10e6; bt=20; tb=bt/B; kb=B/tb
for fs in [40e6, 160e6, 640e6]:
    nfft=1<<22
    f = np.fft.fftshift(np.fft.fftfreq(nfft, 1/fs))
    _, sb = radar.lfm_chirp(B, tb, fs)
    Sb = np.fft.fftshift(np.fft.fft(sb, nfft))/fs
    pn = np.abs(Sb)**2/(tb/B)
    x1 = np.sqrt(2*kb)*(-tb/2 - f/kb); x2 = np.sqrt(2*kb)*(tb/2 - f/kb)
    s1,c1 = special.fresnel(x1); s2,c2 = special.fresnel(x2)
    pf = ((c2-c1)**2+(s2-s1)**2)/(2*kb)/(tb/B)
    inner = np.abs(f)<=0.4*B
    print(fs, len(sb), np.max(np.abs(pn[inner]-pf[inner])), 10*np.log10(pn[inner].min()), 10*np.log10(pf[inner].min()))
