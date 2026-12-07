import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
c = radar.C_LIGHT
# Ex 6.1 radar equation
for tau in [1e-6, 100e-6]:
    snr = radar.radar_equation_snr(1.0, 33, 3e9, 1.0, 100e3, 1/tau, 3.0, 4.0)
    print(tau, 'snr per watt dB', radar.db10(snr))
need = radar.from_db10(13.2)
s1 = radar.radar_equation_snr(1.0, 33, 3e9, 1.0, 100e3, 1/1e-6, 3.0, 4.0)
print('P needed 1us', need/s1)
s100 = radar.radar_equation_snr(1.0, 33, 3e9, 1.0, 100e3, 1/100e-6, 3.0, 4.0)
print('P needed 100us', need/s100)
# NLFM prototype
B,T,fs = 10e6,100e-6,40e6
N = int(round(T*fs))
t = (np.arange(N)-(N-1)/2)/fs
for name in ['hamming']:
    ff = np.linspace(-B/2,B/2,200001)
    W = 0.54+0.46*np.cos(2*np.pi*ff/B)
    cum = np.concatenate([[0], np.cumsum(0.5*(W[1:]+W[:-1])*np.diff(ff))])
    tf = cum/cum[-1]*T - T/2   # time at which frequency f is visited
    finst = np.interp(t, tf, ff)
    ph = 2*np.pi*np.cumsum(finst)/fs
    s = np.exp(1j*ph)
    y = radar.pulse_compress(s, s)
    print('NLFM', radar.compressed_pulse_metrics(y, fs))
    fd=50e3
    yd = radar.pulse_compress(s*np.exp(2j*np.pi*fd*t), s)
    print('NLFM dop', radar.db20(np.abs(yd).max()/np.abs(y).max()), radar.compressed_pulse_metrics(yd, fs))
_, lf = radar.lfm_chirp(B,T,fs)
for bt in [20,50,100,200,1000]:
    Tb = bt/B
    _, sc = radar.lfm_chirp(B,Tb,fs)
    m0 = radar.compressed_pulse_metrics(radar.pulse_compress(sc,sc), fs)
    mh = radar.compressed_pulse_metrics(radar.pulse_compress(sc,sc,'hamming'), fs)
    print(bt, m0[1]*B, m0[2], mh[1]*B, mh[2])
# Taylor
for sll in [35, 40]:
    w = radar.taylor_weights(N, sll, 5)
    m = radar.compressed_pulse_metrics(radar.pulse_compress(lf, lf, w), fs)
    print('taylor', sll, m[1]*B, m[2], radar.window_snr_loss_db(w))
for nm in ['rect','hamming','hann']:
    w = radar.compression_taper(nm, N)
    m = radar.compressed_pulse_metrics(radar.pulse_compress(lf, lf, nm), fs)
    print(nm, m[1]*B, m[2], radar.window_snr_loss_db(w))
