"""Run the tests reworked to use helpers.py compile helpers (run from test/python)."""
import sys, unittest
sys.path.insert(0, ".")
sys.argv = ["x", "--run_slow"]
names = ["function.Functiontests.test_codegen_pool_double",
         "function.Functiontests.test_codegen_options"]
r = unittest.TextTestRunner(verbosity=2).run(unittest.TestLoader().loadTestsFromNames(names))
sys.exit(1 if r.failures or r.errors else 0)
