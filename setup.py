"""
Build the Fortran programs (make -C fortran) with "pip install -e .".

The install has to be editable (-e), because the pipeline looks for the
programs in this source tree.  Everything else is in pyproject.toml.
"""
import os
import shutil
import subprocess

from setuptools import setup
from setuptools.command.build_py import build_py

HERE = os.path.dirname(os.path.abspath(__file__))


class BuildWithFortran(build_py):
    def run(self):
        if shutil.which("gfortran") is None:
            raise SystemExit("gfortran is not on the PATH: install it (e.g. "
                             "conda install -c conda-forge gfortran, or "
                             "brew install gcc) and run pip install -e . again")
        subprocess.run(["make", "-C", os.path.join(HERE, "fortran")],
                       check=True)
        super().run()


setup(cmdclass={"build_py": BuildWithFortran})
