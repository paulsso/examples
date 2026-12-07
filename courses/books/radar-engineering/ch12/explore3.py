import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
fc, bw, tc, ns, nch, tr = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
lam=float(radar.wavelength(fc)); dr=float(radar.fmcw_range_resolution(bw)); fs=ns/tc
dv=float(radar.fmcw_velocity_resolution(fc,tr,nch))
for v,R in ((25.0,5.0),(2.0,5.0),(-4.5,12.3),(15.0,5.0)):
    b=radar.fmcw_chirp_sequence([R],[v],fc,bw,tc,ns,nch,tr)
    up=8
    F=np.fft.fftshift(np.fft.fft(np.fft.fft(b, ns*up, axis=1), nch*up, axis=0),axes=0)
    iv,ir=np.unravel_index(np.argmax(np.abs(F)),F.shape)
    print(v, 'rate', (iv-nch*up//2)/up*dv, 'range', ir/up*dr, 'centre pred', ((v*79/77+16.2229)%(32.4459))-16.2229)
