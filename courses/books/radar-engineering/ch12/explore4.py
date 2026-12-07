import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
C=radar.C_LIGHT
fc_s, v, prf, br, tau, fs_s = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
lam=float(radar.wavelength(fc_s)); m_az, n_rg, r_near = 1024, 512, 2900.0
drg=C/(2*fs_s)
tg = np.array([[0.0, r_near + 80 * drg, 1.0], [25.0, r_near + 64 * drg, 1.0], [-20.0, r_near + 104 * drg, 1.0]])
print('drg',drg,'c/2B',C/(2*br),'tg',tg[:,1])
raw=radar.sar_raw_data(tg,fc_s,v,prf,m_az,2.0,br,tau,fs_s,r_near,n_rg)
raw1=radar.sar_raw_data(tg[:1],fc_s,v,prf,m_az,2.0,br,tau,fs_s,r_near,n_rg)
lit=np.any(raw1!=0,axis=1); print('lit',lit.sum(), np.nonzero(lit)[0][[0,-1]])
print('nonzero per pulse', (raw1[512]!=0).sum())
rc=radar.sar_range_compress(raw1,br,tau,fs_s)
print('rc peak', np.abs(rc).max(), 'at', np.unravel_index(np.argmax(np.abs(rc)),rc.shape))
print('rc IRW (m)', radar.impulse_response_width(rc[512])*drg)
img=radar.sar_range_doppler_image(raw1,fc_s,v,prf,br,tau,fs_s,r_near,True,3000.0)
print('img peak', np.abs(img).max(), 'ratio to 240*lit', np.abs(img).max()/(240*lit.sum()))
# migration curve
eta=(np.arange(m_az)-m_az/2)/prf
idx=np.nonzero(lit)[0]
for m in [idx[0], idx[0]+90, idx[0]+180, 512, idx[-1]]:
    line=np.abs(rc[m]); j=np.argmax(line)
    # parabolic interp
    a,b,c=line[j-1],line[j],line[j+1]; jj=j+0.5*(a-c)/(a-2*b+c)
    R=np.sqrt(tg[0,1]**2+(v*eta[m])**2)
    print(m, eta[m], v*eta[m], 'pred col', (R-r_near)/drg, 'meas', jj)
# exact edge
x=lam/(2*2.0); print('exact half-aperture', tg[0,1]*x/np.sqrt(1-x*x), 'exact migration', tg[0,1]*(1/np.sqrt(1-x*x)-1))
# instantaneous doppler of slow time at range col
col=raw1[:,80+120]  # inside pulse
ph=np.angle(col[1:]*np.conj(col[:-1]))*prf/(2*np.pi)
print('doppler at edges', ph[idx[0]], ph[idx[-1]-1], 'centre', ph[512])
# image of all three
img3=radar.sar_range_doppler_image(raw,fc_s,v,prf,br,tau,fs_s,r_near,True,3000.0)
for x0,r0,_ in tg:
    ia=int(round(x0*prf/v+m_az/2)); ir=int(round((r0-r_near)/drg))
    print('target',x0,r0,'peak',np.abs(img3[ia,ir]), radar.impulse_response_width(img3[:,ir])*v/prf)
# range doppler domain before RCMC
rd=np.fft.fft(radar.sar_range_compress(raw,br,tau,fs_s),axis=0)
f=np.fft.fftfreq(m_az,1/prf)
for fe in (0,25,-25,45,-45):
    k=int(round(fe*m_az/prf))%m_az
    row=np.abs(rd[k])
    for x0,r0,_ in tg:
        c0=int(round((r0-r_near)/drg)); seg=row[c0-2:c0+12]; j=np.argmax(seg)+c0-2
        a,b,c=row[j-1],row[j],row[j+1]; jj=j+0.5*(a-c)/(a-2*b+c)
        D=np.sqrt(1-(lam*f[k]/(2*v))**2)
        print(' f',f[k],'target',x0,'shift meas bins',jj-c0,'pred',r0*(1/D-1)/drg)
