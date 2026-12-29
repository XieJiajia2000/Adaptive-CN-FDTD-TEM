    Module Mod_Parameters
    !定义全局参数

    real(8), parameter :: pi = 3.141592653589793d0
    !parameter(pi = 3.141592653589793d0)
    !parameter(muz = 1.256637061435917d-6) ! 真空磁导率.
    parameter(bandwidth_max = 13)		  ! 稀疏系数矩阵最大带宽

    ! Global Scalars:
    character(len = 256)::inputfile          ! Name of the input file.
    integer::NX,NY,NZ         ! Number of cells in the x-, y-, and z-directions.
    integer::XS,YS,ZS         ! Tx loop center is at the bottom face center
    ! of the cell (i0,j0,k0).(同MATLAB的XS YS ZS)
    real*8::muz
    integer::n_ex,n_ey,n_ez	  !ex,ey,ez（除去边界）未知数个数
    integer::ndof             !ex,ey,ez（除去边界）未知数三者总数，便于给W_E分配空间
    integer::n_max                      ! Maximum number of iterations.
    integer::n_stop						! 计算到设定时间需要多少步
    real*8::time_total					! 计算到多少s.
    real*8::sig_min					    ! 最小电导率.
    real*8::GridSize_min			    ! 最小网格尺寸.
    real*8::I_s
    integer::SourceGridNum				! 等价于sqrt(n_subloop)
    real*8::L_loop					    ! Length of Tx loop.
    integer::n_subloop				    ! Number of subloops.
    real*8::L_subloop					! Length of subloops.
    real*8::subloop_x,subloop_y	        ! Coordinate of the subloop center.
    real*8::t0					        ! Initial time of electric field and magnetic field.
    real*8::Alpha		                ! Coefficient in the time step size calculation equation.
    real*8::dt_min
    real*8::r_adapt
    real*8::alpha_safe
	integer::nnz						!系数矩阵总非0元个数

    ! Global Arrays:
    real*8,allocatable::dx(:)               ! Grid size in the x direction.
    real*8,allocatable::dy(:)               ! Grid size in the y direction.
    real*8,allocatable::dz(:)               ! Grid size in the z direction.
    real*8,allocatable::dx_c(:)			        ! x方向网格中点到中点的步长
    real*8,allocatable::dy_c(:)			        ! y方向网格中点到中点的步长
    real*8,allocatable::dz_c(:)			        ! z方向网格中点到中点的步长
    real*8,allocatable::coordinate_x(:)	        ! x方向网格点的坐标
    real*8,allocatable::coordinate_y(:)	        ! y方向网格中的坐标
    real*8,allocatable::coordinate_z(:)	    ! z方向网格中的坐标

    real*8,allocatable::sig(:,:,:)	 	    ! Model conductivity.
    real*8,allocatable::EX(:,:,:,:)         ! EX.
    real*8,allocatable::EY(:,:,:,:)         ! Ey.
    real*8,allocatable::EZ(:,:,:,:)         ! Ez.
    real*8,allocatable::W_E(:)				! W_E=[EX EY EZ]'n时刻
    real*8,allocatable::W_E1(:)			    ! W_E=[EX EY EZ]'n+1时刻
    real*8,allocatable::HX(:,:,:,:)         ! HY.
    real*8,allocatable::HY(:,:,:,:)         ! Hy.
    real*8,allocatable::HZ(:,:,:,:)         ! HZ.
    

    

    real*8,allocatable::a0(:)               !(2*gamma-sig*dt(n))/(2*gamma+sig*dt(n))  右端系数矩阵每一行要＋的系数a0
    real*8,allocatable::a1(:)               !dt(n)/(2*gamma+sig*dt(n))  稀疏系数矩阵A每一行乘以的系数a1

   

    EndModule Mod_Parameters