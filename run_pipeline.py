import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import confeng
d = sys.argv[1]; kind = sys.argv[2]; out = sys.argv[3]
if kind == "fault": plys = [d + "/surface_%d.ply" % k for k in range(5)]; vr = {0: 4, 1: 4, 2: 4, 3: 4}; vs = {0: -1, 1: -1, 2: 1, 3: 1}
else: plys = [d + "/surface_%d.ply" % k for k in range(3)]; vr = {}; vs = {}
t = time.time(); pl = confeng.Pipeline(plys, vr, vs, M=30000 if kind != "fault" else 15000, threads=int(os.environ.get("THREADS", 0)), seed=0); print("load %.2fs" % (time.time() - t), "areas", np.round(pl.areas, 3))
t = time.time(); P, S, fx, res = pl.run(N=int(os.environ.get("N", 1200)), maxit=int(os.environ.get("MAXIT", 80)), seed=int(os.environ.get("SEED", 1))); res["wall"] = time.time() - t
print(json.dumps(res, indent=1)); json.dump(res, open(out + ".json", "w"), indent=1); np.savez(out + ".npz", P=P, S=S, fixed=fx)
