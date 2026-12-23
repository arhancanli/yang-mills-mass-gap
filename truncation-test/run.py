"""Runs a list of jobs, two at a time, nice 15, in the foreground.  python -I run.py <workdir> <jobfile> <maxseconds>
A job = one line: tag program args...   Output goes to <workdir>/out/tag.txt.  A job whose output exists is skipped.  Stops starting jobs after maxseconds."""
import sys,os,subprocess,time,threading,re
W,jf,mx=sys.argv[1],sys.argv[2],float(sys.argv[3]); os.makedirs(W+'/out',exist_ok=True); t0=time.time()
jobs=[l.split() for l in open(jf) if l.strip() and l[0]!='#']; jobs=[j for j in jobs if not os.path.exists(f'{W}/out/{j[0]}.txt')]; lock=threading.Lock(); done=[]
def free():
    return int(re.search(r'(\d+)%',subprocess.run(['memory_pressure'],capture_output=True,text=True).stdout.strip().split('\n')[-1]).group(1))
def work():
    while True:
        with lock:
            if not jobs or time.time()-t0>mx: return
            while free()<35:      # gate: wait, bounded by maxseconds
                time.sleep(5)
                if time.time()-t0>mx: print('memory below 35 per cent until the time limit'); return
            j=jobs.pop(0)
        r=subprocess.run(['nice','-n','15',f'{W}/{j[1]}']+j[2:],capture_output=True,text=True,cwd=W)
        if r.returncode: print('FAILED',j,r.returncode,r.stderr[-200:]); continue
        open(f'{W}/out/{j[0]}.txt','w').write(r.stdout); done.append(j[0])
T=[threading.Thread(target=work) for _ in range(2)]
[t.start() for t in T]; [t.join() for t in T]
u=os.times(); print('done',len(done),'left',len(jobs),'wall %.0f s, child cpu %.0f s'%(time.time()-t0,u.children_user+u.children_system))
