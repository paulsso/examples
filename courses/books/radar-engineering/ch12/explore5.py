import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
C=radar.C_LIGHT
fc_s, v, prf, br, tau, fs_s = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
lam=float(radar.wavelength(fc_s)); m_az, n_rg, r_near = 1024, 512, 2900.0
drg=C/(2*fs_s)
tg = np.array([[0.0, r_near + 80 * drg, 1.0], [25.0, r_near + 64 * drg, 1.0], [-20.0, r_near + 104 * drg, 1.0]])
def peak_pos(line, up=16):
    n=len(line); s=np.fft.fft(line); pad=np.zeros(n*up,complex); pad[:n//2]=s[:n//2]; pad[-(n-n//2):]=s[n//2:]
    y=np.abs(np.fft.ifft(pad)); j=int(np.argmax(y)); a,b,c=y[j-1],y[j],y[(j+1)%len(y)]
    return (j+0.5*(a-c)/(a-2*b+c))/up
raw=radar.sar_raw_data(tg,fc_s,v,prf,m_az,2.0,br,tau,fs_s,r_near,n_rg)
raw1=radar.sar_raw_data(tg[:1],fc_s,v,prf,m_az,2.0,br,tau,fs_s,r_near,n_rg)
rc=radar.sar_range_compress(raw1,br,tau,fs_s)
eta=(np.arange(m_az)-m_az/2)/prf
for m in [152, 242, 332, 422, 512]:
    R=np.sqrt(tg[0,1]**2+(v*eta[m])**2)
    print(m, v*eta[m], 'pred', (R-tg[0,1])/drg, 'meas', peak_pos(rc[m])-80)
rd=np.fft.fft(radar.sar_range_compress(raw,br,tau,fs_s),axis=0)
f=np.fft.fftfreq(m_az,1/prf)
for fe in (10,20,30,40,45):
    k=int(round(fe*m_az/prf))%m_az
    for x0,r0,_ in tg:
        c0=int(round((r0-r_near)/drg))
        seg=rd[k].copy(); 
        mm=np.zeros(n_rg,bool); mm[c0-3:c0+10]=True
        # isolate target: take window around
        line=np.where(mm,seg,0)
        jj=peak_pos(rd[k])  # global, may pick other target
        D=np.sqrt(1-(lam*f[k]/(2*v))**2)
        # local peak
        up=16; n=n_rg; s=np.fft.fft(rd[k]); pad=np.zeros(n*up,complex); pad[:n//2]=s[:n//2]; pad[-(n-n//2):]=s[n//2:]
        y=np.abs(np.fft.ifft(pad)); lo=(c0-3)*up; j=lo+int(np.argmax(y[lo:(c0+10)*up])); a,b,c=y[j-1],y[j],y[j+1]; pos=(j+0.5*(a-c)/(a-2*b+c))/up
        print(' f %.2f x %+.0f meas %.3f pred %.3f'%(f[k],x0,pos-(r0-r_near)/drg,r0*(1/D-1)/drg))
