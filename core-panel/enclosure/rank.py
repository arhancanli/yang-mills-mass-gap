# Vacuum of a free massless lattice field in 3+1 dimensions (continuous time): eigenvalues of the reduced density matrix of a cube r^3,
# six copies (2 polarisations x 3 colours): least number of states N(eps) that carry the weight 1-eps. Ky Fan: no dictionary of N states does better.
import numpy as np
M=48;k=2*np.pi*np.fft.fftfreq(M);K=sum(np.meshgrid(*[4*np.sin(k/2)**2]*3,indexing='ij'));K+= (2*np.pi/M)**2/4   # small mass as infrared cut
w=np.sqrt(K);X=np.fft.ifftn(1/(2*w)).real;Pm=np.fft.ifftn(w/2).real
for r in (1,2,3):
    s=np.array(np.meshgrid(*[range(r)]*3,indexing='ij')).reshape(3,-1);d=(s[:,:,None]-s[:,None,:])%M
    nu=np.sqrt(np.maximum(np.linalg.eigvals(X[tuple(d)]@Pm[tuple(d)]).real,0.25)); q=np.clip((nu-.5)/(nu+.5),1e-16,None); q=np.sort(q)[::-1]
    S=6*np.sum(-np.log(1-q)-q/(1-q)*np.log(q)); h=0.004; nb=int(45/h); cnt=np.zeros(nb); cnt[0]=1.0      # histogram of -log p, relative to the largest
    for x in np.repeat(q[q>1e-13],6):
        st=max(1,int(round(-np.log(x)/h)))
        for i in range(st,nb): cnt[i]+=cnt[i-st]      # geometric series: any occupation number
    p=np.exp(6*np.sum(np.log(1-q))-h*np.arange(nb)); cw=np.cumsum(cnt*p); cn=np.cumsum(cnt); o=[]
    for e in (1e-1,1e-2,1e-3,1e-4,1e-6):
        j=np.searchsorted(cw,(1-e)*cw[-1]); o.append('%.0e:%.1e'%(e,cn[min(j,nb-1)]))
    print('r=%d modes=%d largest q=%.3f entropy=%.2f captured=%.4f  N(eps) '%(r,6*r**3,q[0],S,cw[-1]),' '.join(o),flush=True)
