# Fails unless both outputs exist, agree, and every planted wrong case was rejected by both programs.
import json,sys
a,b=(json.load(open(f)) for f in sys.argv[1:3])
t={'quarter bound proved by both':a['quarter'] is True and b['quarter'] is True,
 'star beta_W equal':a['star_beta_W_1e-4']==b['star_beta_W_1e-4'],'single link 0.3333 passes':a['single_3333'] is True and b['single_3333'] is True,
 'forest data equal':a['forest']==b['forest'] and a['forest']['active_partners']==[12] and a['forest']['one_forest_link_per_plaquette'],
 'star data equal':a['star']['pairs']==b['star']['pairs']==24 and a['star']['same_star_graph'] and a['star']['each_link_enters_six_stars_once'] and b['star']['each_link_enters_six_stars_once'],
 'planted cases rejected by both':len(a['planted_rejected'])==len(b['planted_rejected'])==4 and all(a['planted_rejected'].values()) and all(b['planted_rejected'].values())}
for k,v in t.items(): print(('ok   ' if v else 'FAIL ')+k)
print('RESULT','AGREE star beta_W = %.4f'%(a['star_beta_W_1e-4']/1e4) if all(t.values()) else 'DISAGREE'); sys.exit(not all(t.values()))
