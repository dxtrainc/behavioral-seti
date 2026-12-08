# zeus pandas is broken (numpy ABI mismatch); make "import pandas" fail cleanly so pyarrow works without it
import sys, importlib.abc
class _NoPandas(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path, target=None):
        if name == "pandas" or name.startswith("pandas."):
            raise ImportError("pandas disabled")
sys.meta_path.insert(0, _NoPandas())
