import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
from scipy import special
c = radar.C_LIGHT
B,T,fs = 10e6,100e-6,40e6
t, s = radar.lfm_chirp(B,T,fs); N=len(s); k=B/T
# spectrum stationary phase
for bt in [20, 100, 1000]:
    Tb = bt/B; tb, sb = radar.lfm_chirp(B, Tb, fs); kb = B/Tb
    nfft = 1<<20
    S = np.fft.fftshift(np.fft.fft(sb, nfft))/fs * np.exp(-2j*np.pi*np.fft.fftshift(np.fft.fftfreq(nfft,1/fs))*tb[0])
    f = np.fft.fftshift(np.fft.fftfreq(nfft, 1/fs))
    P = np.abs(S)**2 / (Tb/B)
    inb = np.abs(f) <= 0.4*B
    # Fresnel closed form
    def fres(f):
        x1 = np.sqrt(2*kb)*(-Tb/2 - f/kb); x2 = np.sqrt(2*kb)*(Tb/2 - f/kb)
        S1,C1 = special.fresnel(x1); S2,C2 = special.fresnel(x2)
        return ((C2-C1)**2 + (S2-S1)**2)/(2*kb)
    Pf = fres(f[inb])/(Tb/B)
    print(bt, 'mean', P[inb].mean(), 'min/max dB', radar.db10(P[inb].min()), radar.db10(P[inb].max()), 'fresnel', radar.db10(Pf.min()), radar.db10(Pf.max()), 'maxdiff', np.max(np.abs(P[inb]-Pf)))
    inb2 = np.abs(f)<=B/2
    print('  energy in band', np.sum(np.abs(S[inb2])**2)*(f[1]-f[0])/Tb, 'parseval', np.sum(np.abs(S)**2)*(f[1]-f[0])/Tb)
# two targets
for sep in [1.0, 1.5, 2.0]:
    for ph in [0, 90, 180]:
        d = sep/B*fs
        # fractional delay: use continuous model: echo with delay via chirp formula
        n = N + 200
        tt = (np.arange(n) - 100 - (N-1)/2)/fs
        def echo(tau):
            u = tt - tau
            return np.where(np.abs(u)<=T/2, np.exp(1j*np.pi*k*u**2), 0)
        rx = echo(0) + np.exp(1j*np.deg2rad(ph))*echo(sep/B)
        y = np.abs(radar.pulse_compress(rx, s))
        z = N-1+100
        # values at the two target lags and midpoint (interpolate by exact computing? midpoint index)
        mid = sep/B/2*fs
        # use FFT upsampling
        up=16; Y = np.fft.fft(radar.pulse_compress(rx,s)); m=len(Y)*up
        P = np.zeros(m, complex); h=(len(Y)+1)//2; P[:h]=Y[:h]; P[m-(len(Y)-h):]=Y[h:]
        yi = np.abs(np.fft.ifft(P)*up)
        zi = z*up; 
        a = yi[zi]; b = yi[int(round((z+sep/B*fs)*up))]; mm = yi[int(round((z+mid)*up))]
        x = np.sinc
        th = np.abs(1 + np.exp(1j*np.deg2rad(ph))*x(sep))*N, np.abs(x(sep/2)*(1+np.exp(1j*np.deg2rad(ph))))*N
        print(sep, ph, a/N, b/N, mm/N, 'dip dB', radar.db20(mm/max(a,b)), 'sinc', th[0]/N, th[1]/N)
