from distutils.core import setup, Extension
#from setuptools import setup, Extension


def main():
	extra_compile_args = []
	#extra_compile_args = extra_compile_args + ['-O3', '-Wno-error=declaration-after-statement', '-std=c++17']
	extra_compile_args = extra_compile_args + ['-O3', '-Wno-error=declaration-after-statement', '-std=c++11','-std=c99']
	
	ext_modules = Extension(
		"hapLoader",
		sources = ["haplotype_index.cpp", "utils.c", "tools.cpp"],
		depends = ["haplotype_index.hpp", "utils.h", "tools.hpp"],
		libraries = ['z', 'm', 'pthread', 'gomp'],
		extra_compile_args=extra_compile_args
		)
	
	setup(name="hapLoader", ext_modules=[ext_modules])

if __name__ == "__main__":
    main()