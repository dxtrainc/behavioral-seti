# exercises checks (a) and (b) of the driver on the rehearsal arrangement by lowering the thresholds (test mode only; writes nothing kept by the driver)
import sys, os
src=open(os.path.expanduser("~/d26/d26_run.py")).read()
src=src.replace("thr=np.quantile(T,0.995,axis=0)","thr=np.quantile(T,0.995,axis=0); thr[:2]=-10").replace("/test/TEST_GATES.txt","/test/CHECKTEST_scratch.txt")
sys.argv=["d26_run.py","test"]; exec(compile(src,"d26_run_patched","exec"))
