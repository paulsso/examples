import sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-radar/radar-engineering')
import numpy as np, radar
C=radar.C_LIGHT
fc_s, v, prf, br, tau, fs_s = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
m_az, n_rg, r_near = 1024, 512, 2900.0; drg=C/(2*fs_s)
tg=np.array([[0.0, r_near+80*drg,1.0]])
for D in (2.0,4.0,8.0):
    raw=radar.sar_raw_data(tg,fc_s,v,prf,m_az,D,br,tau,fs_s,r_near,n_rg)
    img=radar.sar_range_doppler_image(raw,fc_s,v,prf,br,tau,fs_s,r_near,True,tg[0,1])
    print(D, radar.impulse_response_width(img[512,:])*drg)
