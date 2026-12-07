import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
fc, bw, tc, ns, nch, tr = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
lam=float(radar.wavelength(fc)); dr=float(radar.fmcw_range_resolution(bw)); fs=ns/tc
dv=float(radar.fmcw_velocity_resolution(fc,tr,nch))
# two-target resolution
nfft=4096
for sep in (0.075,0.025):
    pair=radar.fmcw_chirp_sequence([5.0,5.0+sep],[0,0],fc,bw,tc,ns,1,tr)[0]
    sp=np.abs(np.fft.fft(pair,nfft)); r=np.arange(nfft)*dr*ns/nfft
    m=(r>4.7)&(r<5.4); s=sp[m]; rr=r[m]
    pk=[i for i in range(1,len(s)-1) if s[i]>s[i-1] and s[i]>s[i+1] and s[i]>0.5*s.max()]
    print(sep, [round(rr[i],4) for i in pk], [round(s[i]/s.max(),3) for i in pk])
    # dip
    if len(pk)==2: print(' dip', s[pk[0]:pk[1]].min()/s.max())
# windows
one=radar.fmcw_chirp_sequence([5.0],[0],fc,bw,tc,ns,1,tr)[0]
for name,w in (('rect',np.ones(ns)),('hann',np.hanning(ns)),('hannp',0.5-0.5*np.cos(2*np.pi*np.arange(ns)/ns))):
    sp=np.abs(np.fft.fft(one*w,nfft*4)); sp/=sp.max(); db=20*np.log10(sp+1e-30)
    i=np.argmax(sp); lo=i
    while sp[lo-1]<sp[lo]: lo-=1
    hi=i
    while sp[(hi+1)%len(sp)]<sp[hi]: hi+=1
    side=np.concatenate([sp[:lo+1],sp[hi:]])
    print(name, 'peak bin', i/16, 'PSL', 20*np.log10(side.max()), 'IRW bins', radar.impulse_response_width(np.fft.fft(one*w))  , 'loss', radar.window_snr_loss_db(w))
# doppler scale
beat=radar.fmcw_chirp_sequence([5.0],[2.0],fc,bw,tc,ns,nch,tr)
rp=np.fft.fft(beat,axis=1); ir=np.argmax(np.abs(rp[0]))
col=rp[:,ir]
ph=np.angle(np.sum(col[1:]*np.conj(col[:-1])))
print('rate from phase at peak range bin', ph*lam/(4*np.pi*tr), 'ratio', ph*lam/(4*np.pi*tr)/2, (fc+bw/2)/fc)
# phase at sample 0
b0=beat[:,0]; print('sample0', np.angle(b0[1]*np.conj(b0[0])), 4*np.pi*2*tr/lam)
# migration loss
for v in (0,2,4.5,10,15,16):
    b=radar.fmcw_chirp_sequence([5.0],[v],fc,bw,tc,ns,nch,tr)
    m=np.abs(radar.fmcw_range_doppler_map(b)).max()
    print(v, 'peak',m, 20*np.log10(m/(ns*nch)), 'walk bins', v*nch*tr/dr)
