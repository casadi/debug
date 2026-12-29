import ctypes, glob, os, subprocess, sys
import numpy as np
import casadi as ca
print("casadi", ca.__version__, ca.__file__)
d = os.path.dirname(ca.__file__)
plug = glob.glob(os.path.join(d, "libcasadi_linsol_lapacklu*"))
print("plugin", plug)
if plug and sys.platform == "darwin":
    print(subprocess.run(["otool", "-L", plug[0]], capture_output=True, text=True).stdout)

B = ca.DM([[1, 2], [3, 4]])
cases = [ca.DM([[1, 1e20], [1, 1]]), ca.DM([[1e-8, 2e-8], [3e8, 1e8]]), ca.DM([[1, 1e-10], [1, 3e-10]])]
for k, A in enumerate(cases):
    for eq in [False, True]:
        s = ca.Linsol("s", "lapacklu", A.sparsity(), {"equilibration": eq})
        for tr in [False, True]:
            X = s.solve(A, B, tr)
            res = float(ca.norm_inf(ca.mtimes(A.T if tr else A, X) - B))
            print("case %d equilibration=%s tr=%s residual=%.3e X=%s" % (k, eq, tr, res, np.array(X).ravel().tolist()))

# Call dgeequ/dlaqge from the LAPACK the plugin uses
libs = []
if sys.platform == "darwin":
    libs.append("/System/Library/Frameworks/Accelerate.framework/Versions/A/Accelerate")
for p in libs:
    L = ctypes.CDLL(p)
    i = ctypes.c_int; dbl = ctypes.c_double
    for k, A in enumerate(cases):
        a = np.asfortranarray(np.array(A), dtype=float)
        m = i(2); lda = i(2)
        r = (dbl * 2)(); c = (dbl * 2)()
        rowcnd = dbl(); colcnd = dbl(); amax = dbl(); info = i(-100)
        L.dgeequ_(ctypes.byref(m), ctypes.byref(m), a.ctypes.data_as(ctypes.POINTER(dbl)), ctypes.byref(lda),
                  r, c, ctypes.byref(rowcnd), ctypes.byref(colcnd), ctypes.byref(amax), ctypes.byref(info))
        equed = ctypes.create_string_buffer(b"?", 2)
        L.dlaqge_(ctypes.byref(m), ctypes.byref(m), a.ctypes.data_as(ctypes.POINTER(dbl)), ctypes.byref(lda),
                  r, c, ctypes.byref(rowcnd), ctypes.byref(colcnd), ctypes.byref(amax), equed, ctypes.c_size_t(1))
        print("%s case %d: info=%d r=%s c=%s rowcnd=%.3e colcnd=%.3e amax=%.3e equed=%r scaled=%s" % (
            os.path.basename(p), k, info.value, list(r), list(c), rowcnd.value, colcnd.value, amax.value,
            equed.raw[:1], a.ravel(order="F").tolist()))
