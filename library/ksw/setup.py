#!/usr/bin/env python
# coding=utf-8

from distutils.core import setup, Extension
from Cython.Build import cythonize

# define the extension module
extensions = cythonize([
    Extension("ksw_module", ["ksw.c"], extra_compile_args=['-O3', '-Wno-error=declaration-after-statement'])
])

#extensions = Extension('ksw_module', sources=['ksw.c'])

setup(name="ksw",
      version='0.1',
      license='MIT',
      description='Python implementation of ksw used in bwa',
      long_description="Python implementation of ksw algorithm(Used for local and global alignment). Please visit the github pages for more details.",
      author='ydliu',
      author_email="ydliu@hit.edu.cn",
      ext_modules=extensions
    )
