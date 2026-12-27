project(
    'pyvttrac',
    'c', 'fortran',
    version: '3.0.0',
    license: 'BSD-2-Clause',
    meson_version: '>=1.1.0',
    default_options: [
        'buildtype=release',
        'fortran_std=legacy',
    ],
)

py_mod = import('python')
py = py_mod.find_installation(pure: false)

fc = meson.get_compiler('fortran')

omp_dep = dependency('openmp', language: 'fortran', required: get_option('use_openmp'))

# -fopenmp-simd: honor the `!$omp simd` directives of lanes.f90 in a build
# without OpenMP, too. -fno-loop-unroll-and-jam: GCC's unroll-and-jam would
# otherwise rearrange the same loops such that they can no longer be vectorized,
# which makes them about four times slower.
fortran_args = ['-cpp'] + fc.get_supported_arguments('-fopenmp-simd', '-fno-loop-unroll-and-jam')
if get_option('native_optimization')
    fortran_args += fc.get_supported_arguments('-march=native')
endif
if get_option('debug_bounds_check')
    fortran_args += fc.get_supported_arguments('-fcheck=bounds', '-fbacktrace')
endif

# Never add -ffast-math/-Ofast (or any flag implying -fno-signed-zeros/
# -ffinite-math-only/-fassociative-math) to fortran_args. Missing pixels can be
# NaN, and windows without a score are; has_missing() and locate_max() rely on
# IEEE-compliant comparisons with NaN (always false) to find or skip them. And
# lanes.f90 and shared.f90 rely on the order in which terms are added.

incdir_numpy = run_command(py,
    ['-c', 'import numpy; print(numpy.get_include())'],
    check: true
).stdout().strip()

incdir_f2py = run_command(py,
    ['-c', 'import numpy.f2py; print(numpy.f2py.get_include())'],
    check: true
).stdout().strip()

inc_np = include_directories(incdir_numpy, incdir_f2py)

subdir('src/pyvttrac')
