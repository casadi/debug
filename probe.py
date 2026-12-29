# Rebuild J / J_ref of function.py:test_inline_linear_interpolant and compare repeatedly
import sys, numpy as np, casadi as ca
print(ca.__version__, flush=True)
N, M = 3, 4
np.random.seed(0)
d_knots = [list(np.linspace(0,1,N)), list(np.linspace(0,1,M))]
data0 = np.random.random([N, M]); data1 = np.random.random([N, M])
d = np.vstack((data0.ravel(order='F'), data1.ravel(order='F'))).ravel(order='F')
only_fd = {"enable_fd": True, "enable_forward": False, "enable_reverse": False}
opts = dict(only_fd, ad_weight_sp=-1, forward_options=only_fd, reverse_options=only_fd)
inp = [[0.2,0.333], ca.vcat(d_knots[0]+d_knots[1]), d, 0]
bad = 0
for k in range(int(sys.argv[1])):
    ref = ca.interpolant('name','linear',[N,M],2,{"lookup_mode":["exact","linear"]}).wrap_as_needed(opts).jacobian()
    J = ca.interpolant('name','linear',[N,M],2,{"inline":True,"lookup_mode":["exact","linear"]}).jacobian()
    for e in range(5):
        a = np.array(J(*inp)[0]); b = np.array(ref(*inp)[0])
        if np.max(np.abs(a-b)) > 1e-8:
            bad += 1
            print("MISMATCH build %d eval %d\nJ=%r\nJ_ref=%r" % (k, e, a.tolist(), b.tolist()), flush=True)
            if bad == 1:
                print(J); J.disp(sys.stdout, True) if hasattr(J, "disp") else None
print("probe bad", bad, flush=True)
