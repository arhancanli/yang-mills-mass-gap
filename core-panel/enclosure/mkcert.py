import json; src=open('sdp.py').read().split("if __name__")[0]; exec(src)
r=solve(0.3,4,2,1.0); json.dump(LAST,open('cert.json','w')); print(r)
