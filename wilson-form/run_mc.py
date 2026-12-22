"""EVIDENCE only (Monte Carlo on small lattices). First compile: cc -O3 -o mc_form mc_form.c -lm
Usage: python -I run_mc.py PATH_TO_mc_form PART      PART = 1 (hysteresis scan), 2 (open hypercube, specific heat)"""
import subprocess,sys,time
exe,part=sys.argv[1],int(sys.argv[2]); t0=time.time()
def run(D,L,op,P,B,N,hot,seed=1,h=0):
    o=subprocess.run([exe,*map(str,[D,L,op,P,B,N,hot,seed,h])],capture_output=True,text=True).stdout.split('\n')
    f=o[0].split(); return dict(phi=float(f[6]),err=float(f[7]),s=float(f[8]),c=float(f[9]),tau=float(f[10]),chk=o[0].split('check')[-1] if P==1 else ''),([float(x) for x in o[1].split()[1:]] if h else None)
def valley(h):
    k=[(h[max(i-1,0)]+2*h[i]+h[min(i+1,len(h)-1)])/4 for i in range(len(h))]; best=1.0
    for i in range(1,len(k)-1):
        m=min(max(k[:i]),max(k[i+1:]))
        if m>0.004: best=min(best,k[i]/m)
    return best
if part==1:
    print('4D torus 4^4, weight exp(B phi_P), b=BP/2. Mean phi from cold and hot start, 1200 sweeps each. Large difference = two long-lived states.')
    for P,Bs in [(1,[4.0,4.4,4.8]),(2,[3.2,3.4,3.6]),(3,[3.0,3.1,3.2,3.3]),(4,[3.0,3.1,3.2,3.3]),(5,[3.1,3.2,3.3]),(6,[3.1,3.2,3.3,3.4]),(8,[3.0,3.2,3.4,3.6,3.8]),(16,[3.4,3.8,4.2,4.6])]:
        for B in Bs:
            a,_=run(4,4,0,P,B,1200,0,3); b,_=run(4,4,0,P,B,1200,1,3)
            print('P=%d B=%.2f b=%.2f | cold %.4f hot %.4f | diff %+.4f | c %.3f %.3f'%(P,B,B*P/2,a['phi'],b['phi'],a['phi']-b['phi'],a['c'],b['c']))
        sys.stdout.flush()
    print('5D torus 4^5, P=1 (Wilson). Mean plaquette s.')
    for B in [3.2,3.24,3.26,3.28,3.3,3.4]:
        a,_=run(5,4,0,1,B,500,0,3); b,_=run(5,4,0,1,B,500,1,3); print('b=%.3f | cold %.4f hot %.4f | diff %+.4f'%(B/2,a['s'],b['s'],a['s']-b['s'])); sys.stdout.flush()
if part==2:
    print('Open hypercube 2^4 (24 plaquettes, 32 links), histogram of the total action; valley = minimum between two maxima / lower maximum (1 = one maximum)')
    for P,Bs in [(1,[2,4,6,8]),(2,[3,3.5,4,4.5]),(4,[3.6,3.9,4.2,4.5]),(6,[4,4.25,4.5,4.75]),(8,[4.25,4.5,4.75,5]),(12,[4.75,5,5.25,5.5]),(20,[5,5.25,5.5,5.75,6])]:
        out=[]
        for B in Bs:
            a,h=run(4,2,1,P,B,30000,1,3,24); out.append('B=%.2f: %.2f (c %.2f)'%(B,valley(h),a['c']))
        print('P=%d  '%P+'  '.join(out)); sys.stdout.flush()
    print('Torus n^4, P=1: mean plaquette u, c=du/db, ratio b c/u, autocorrelation time, check of E|grad S|^2 = 12 E S/b')
    for n,N in [(3,8000),(4,5000),(6,900)]:
        for b in [1.8,2.0,2.1,2.2,2.3,2.5]:
            a,_=run(4,n,0,1,2*b,N,0,5); print('n=%d b=%.2f u=%.4f c=%.3f  b c/u=%.2f tau=%.0f check %s'%(n,b,a['s'],4*a['c'],4*a['c']*b/a['s'],a['tau'],a['chk']))
        sys.stdout.flush()
print('time %.0f s'%(time.time()-t0))
