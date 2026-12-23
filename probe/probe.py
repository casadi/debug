import sys, time
import numpy as np
import casadi as ca
from multiprocessing.pool import ThreadPool

mode = sys.argv[1]   # seq | thread
objcb = sys.argv[2]  # pycb | pycb_noexc | plain
itcb = sys.argv[3]   # itcb | none
N = 100

opti = ca.Opti()
X = opti.variable(2, N + 1)
pos = X[0, :]
speed = X[1, :]
U = opti.variable(1, N)
T = opti.variable()

class MyCallback(ca.Callback):
  def __init__(self, name, thr, opts={}):
    ca.Callback.__init__(self)
    self.thr = thr
    self.construct(name, opts)
  def eval(self, argin):
    time.sleep(0.001)
    if argin[0] > self.thr:
      raise Exception("let's try an exception")
    return [argin[0]]

if objcb == "plain":
  opti.minimize(T)
else:
  mycallback = MyCallback("mycallback", 10 if objcb == "pycb" else 1e30, {"enable_fd": True, "fd_method": "backward"})
  opti.minimize(mycallback(T))

f = lambda x, u: ca.vertcat(x[1], u - x[1])
dt = T / N
for k in range(N):
  k1 = f(X[:, k], U[:, k])
  k2 = f(X[:, k] + dt / 2 * k1, U[:, k])
  k3 = f(X[:, k] + dt / 2 * k2, U[:, k])
  k4 = f(X[:, k] + dt * k3, U[:, k])
  opti.subject_to(X[:, k + 1] == X[:, k] + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4))
limit = lambda p: 1 - ca.sin(2 * np.pi * p) / 2
opti.subject_to(speed <= limit(pos))
opti.subject_to(opti.bounded(0, U, 1))
opti.subject_to(pos[0] == 0)
opti.subject_to(speed[0] == 0)
opti.subject_to(pos[-1] == 1)
opti.subject_to(T >= 0)
opti.set_initial(speed, 1)
opti.set_initial(T, 1)

class IterationCallback(ca.Callback):
  def __init__(self):
    ca.Callback.__init__(self)
    self.construct("itcb", {})
  def get_n_in(self): return ca.nlpsol_n_out()
  def get_n_out(self): return 1
  def get_sparsity_in(self, i):
    return ca.Sparsity.scalar() if ca.nlpsol_out(i) == 'f' else ca.Sparsity(0, 0)
  def eval(self, arg):
    return [0]

opts = {"ipopt.hessian_approximation": "limited-memory", "ipopt.print_level": 0, "print_time": False}
if itcb == "itcb":
  itc = IterationCallback()
  opts["iteration_callback"] = itc
opti.solver("ipopt", opts)
fun = opti.to_function('opti', [T], [X])
raw = fun.find_function("solver")

n = 4
buffers = [fun.buffer() for _ in range(n)]
def calc(i):
  buf, trig = buffers[i]
  Tv = np.ones((1, 1)); Xv = np.zeros((2, N + 1))
  buf.set_arg(0, memoryview(Tv)); buf.set_res(0, memoryview(Xv))
  trig()
  return Xv
if mode == "seq":
  outs = [calc(i) for i in range(n)]
else:
  outs = ThreadPool(n).map(calc, range(n))
def it(i):
  try: return raw.stats(i + 1)["iter_count"]
  except Exception: return -1
its = [it(i) for i in range(n)]
maxdiff = max(float(np.max(np.abs(o - outs[0]))) for o in outs)
import os
print("RESULT", "blas1" if os.environ.get("OPENBLAS_NUM_THREADS")=="1" else "blasN", mode, objcb, itcb, "iters", its, "maxdiff %.3e" % maxdiff, "VERDICT", "SAME" if maxdiff == 0 else "DIFF")
