# merge.py: concatenate WB1..WB5 into the single self-contained file YMWeakBox.lean
import os,re
d=os.path.dirname(os.path.abspath(__file__))
out=["import Mathlib\n"]
for i in range(1,6):
    s=open(f"{d}/WB{i}.lean").read()
    s=re.sub(r"^import .*\n","",s,flags=re.M)
    out.append(s.strip()+"\n")
open(f"{d}/YMWeakBox.lean","w").write("\n".join(out))
print("written")
