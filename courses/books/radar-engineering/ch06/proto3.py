import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
c = radar.C_LIGHT
B,T,fs = 10e6,100e-6,40e6
t, s = radar.lfm_chirp(B,T,fs); N=len(s); k=B/T
# masking
d = 60
rxs = np.zeros(3*N, complex); rxs[N:2*N] = s
rxw = np.zeros(3*N, complex); rxw[N+d:2*N+d] = radar.from_db20(-35)*s
for w in [None,'hamming']:
    ys = np.abs(radar.pulse_compress(rxs, s, w)); yw = np.abs(radar.pulse_compress(rxw, s, w))
    z = N-1+N; pk = ys[z]
    # strong target sidelobes in window 1.0..2.0 us -> samples 40..80 (use upsampled?)
    win = slice(z+40, z+81)
    print(w, 'weak peak', radar.db20(yw[z+d]/pk), 'strong sidelobe max in 1-2us', radar.db20(ys[win].max()/pk), 'strong at 1.5us', radar.db20(ys[z+d]/pk))
    yb = np.abs(radar.pulse_compress(rxs+rxw, s, w))
    print('   both at 1.5', radar.db20(yb[z+d]/pk))
# sampling below B
for f2 in [40e6, 8e6]:
    t2, s2 = radar.lfm_chirp(B, T, f2)
    fi = radar.instantaneous_frequency(s2, f2)
    print('fs', f2, fi[0], fi[-1], fi.min(), fi.max(), len(s2))
# Doppler table
y0 = radar.pulse_compress(s, s)
r = radar.rect_pulse(T, fs)
yr0 = radar.pulse_compress(r, r)
for fd in [0, 10e3, 50e3, 200e3, 500e3, 2e6]:
    yd = radar.pulse_compress(s*np.exp(2j*np.pi*fd*t), s)
    pt, w3, psl = radar.compressed_pulse_metrics(yd, fs)
    yrd = radar.pulse_compress(r*np.exp(2j*np.pi*fd*t), r)
    print(fd, (pt-(N-1)/fs)*1e6, radar.db20(np.abs(yd).max()/N), radar.db20(1-fd/B), w3*B, psl, 'rect', radar.db20(np.abs(yrd).max()/N), radar.db20(abs(yrd[N-1])/N), radar.db20(abs(np.sinc(fd*T))+1e-300))
