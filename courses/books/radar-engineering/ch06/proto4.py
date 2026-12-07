import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
B,T,fs = 10e6,100e-6,40e6
t, s = radar.lfm_chirp(B,T,fs); N=len(s); k=B/T
ff = np.linspace(-B/2,B/2,200001)
W = 0.54+0.46*np.cos(2*np.pi*ff/B)
cum = np.concatenate([[0], np.cumsum(0.5*(W[1:]+W[:-1])*np.diff(ff))])
tf = cum/cum[-1]*T - T/2
finst = np.interp(t, tf, ff)
ph = 2*np.pi*np.cumsum(finst)/fs
sn = np.exp(1j*ph)
yn0 = radar.pulse_compress(sn, sn)
y0 = radar.pulse_compress(s, s)
for fd in [0, 5e3, 10e3, 20e3, 50e3]:
    for nm, x, yy in [('lfm', s, y0), ('nlfm', sn, yn0)]:
        yd = radar.pulse_compress(x*np.exp(2j*np.pi*fd*t), x)
        m = radar.compressed_pulse_metrics(yd, fs)
        print(fd, nm, radar.db20(np.abs(yd).max()/np.abs(yy).max()), (m[0]-(N-1)/fs)*1e6, m[1]*B, m[2])
print(radar.window_snr_loss_db(np.ones(N)))
# check: instantaneous freq of nlfm
fi = radar.instantaneous_frequency(sn, fs)
print(fi[0], fi[-1], np.diff(fi)[[0, N//2, -1]]*fs)
