mpif90 op_kernel.f90 -diag-enable=all -warn -cpp -O3 -qmkl -fiopenmp -fopenmp-targets=spir64_gen -Xopenmp-target-backend=spir64_gen "-device pvc" -o kernel.x
