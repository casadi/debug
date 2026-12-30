"""Re-run the test-python-long failures of coverage run 52660357732 (run from test/python)."""
import sys, unittest
sys.path.insert(0, ".")
sys.argv = ["x", "--run_slow"]
names = ["daebuilder.Daebuildertests.test_fmu_zip",
         "function.Functiontests.test_codegen_options",
         "function.Functiontests.test_dump",
         "nlp.NLPtests.test_sqpmethod_elastic_soc"]
r = unittest.TextTestRunner(verbosity=2).run(unittest.TestLoader().loadTestsFromNames(names))
sys.exit(1 if r.failures or r.errors else 0)
