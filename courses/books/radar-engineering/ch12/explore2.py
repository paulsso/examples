import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
fc, bw, tc, ns, nch, tr = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
lam=float(radar.wavelength(fc)); dr=float(radar.fmcw_range_resolution(bw)); fs=ns/tc
dv=float(radar.fmcw_velocity_resolution(fc,tr,nch))
def peak_up(b, up=8):
    F=np.fft.fft(np.fft.fft(b, ns*up, axis=1), nch*up, axis=0)
    return np.abs(F).max()
def sincint(D):
    if D==0: return 1
    x=np.linspace(-D/2,D/2,20001); return np.trapezoid(np.sinc(x),x)/D
for v in (0,2,4.5,10,15,16):
    b=radar.fmcw_chirp_sequence([5.0],[v],fc,bw,tc,ns,nch,tr)
    p=peak_up(b); D=v*nch*tr/dr
    print(v, 'loss dB', 20*np.log10(p/(ns*nch)), 'model', 20*np.log10(sincint(D)), 'walk bins',D)
# 25 m/s folding
b=radar.fmcw_chirp_sequence([5.0],[25.0],fc,bw,tc,ns,nch,tr)
m=np.abs(radar.fmcw_range_doppler_map(b)); iv,ir=np.unravel_index(np.argmax(m),m.shape)
print('25 m/s map row', iv-nch//2, (iv-nch//2)*dv, 'pred start-freq', 25-2*lam/(4*tr), 'pred centre', 25*79/77-2*lam/(4*tr))
F=np.fft.fftshift(np.fft.fft(np.fft.fft(b,axis=1)[:,ir],nch*16)); k=np.argmax(np.abs(F))
print(' fine', (k-nch*8)/16*dv)
