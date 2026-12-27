"""Versions on the search machine. No packages from this list are needed for verification."""
from importlib.metadata import version,PackageNotFoundError
from platform import python_version,system,machine,python_implementation
print(python_implementation(),python_version(),system(),machine())
for pkg in ('numpy','scipy','threadpoolctl','clarabel','mpmath','python-flint','gmpy2'):
    try:print(pkg,version(pkg))
    except PackageNotFoundError:print(pkg,'unavailable')
