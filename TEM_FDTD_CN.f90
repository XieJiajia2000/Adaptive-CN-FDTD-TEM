    module TEM_FDTD_CN
    use mkl_spblas
    use Mod_Parameters
    USE, INTRINSIC :: ISO_C_BINDING
	
    implicit none
	
    real*8, parameter::pi2=3.141592653589793238462643d0/2
	
	contains
	
    Subroutine Sub_Iteration
    !迭代求解
    use lin_solver
	
    integer::xi,yi,zi,n                   ! Temporary loop variables.
    integer::beta                         ! 临时变量
    TYPE(SPARSE_MATRIX_T) :: matrix_A
    INTEGER info
    real*8 :: iter_avg, eps1
	real*8 :: lambda_min, lambda_upper, lambda_candidate, r_cut, omega

    integer :: count_rate, count_start, count_end, itmax
    real    :: elapsed_time
    
	integer :: count_rate_part1, count_start_part1, count_end_part1
	integer :: count_rate_part2, count_start_part2, count_end_part2
	integer :: count_rate_part3, count_start_part3, count_end_part3
    real :: time_part1, time_part2, time_part3, time_part4
	
	real*8, allocatable :: F(:)
	real*8,allocatable::t(:)                ! Time of electric field and magnetic field.
    real*8,allocatable::dt(:)               ! Time step size.
    real*8,allocatable::r_bzt(:)			 ! BZT variation rate.
    real*8,allocatable::lambda_adapt(:)	 ! Step size scaling factor.
	real*8,allocatable::DBZ_Rx(:)           ! dBz/dt at receivers.
    real*8,allocatable::gamma0(:)           ! 虚拟介电常数.
	integer,allocatable :: iter_n(:)
	
	real*8,allocatable::EX_subloop(:,:,:,:) ! Subloop initial field EX.
    real*8,allocatable::EY_subloop(:,:,:,:) ! Subloop initial field Ey.
    real*8,allocatable::EZ_subloop(:,:,:,:) ! Subloop initial field Ez.
    real*8,allocatable::HX_subloop(:,:,:,:) ! Subloop initial field HY.
    real*8,allocatable::HY_subloop(:,:,:,:) ! Subloop initial field Hy.
    real*8,allocatable::HZ_subloop(:,:,:,:) ! Subloop initial field HZ.
	
	real*8,allocatable :: Bz_t_analytical(:), error_relative(:)!解析解
	
    allocate(F(ndof))
    allocate (t(n_max), dt(n_max), DBZ_Rx(n_max), gamma0(n_max), iter_n(n_max), r_bzt(n_max), lambda_adapt(n_max))
	eps1 = 1.0D-10
	!【3.1】初始化时间步及虚拟介电常数
    t0 = 1.13*muz*sig_min*(GridSize_min**2)
    print*,"The values of t0 is:", t0
    t(1) = t0
    dt(1) = Alpha*GridSize_min*sqrt(muz*sig_min*t(1)/6.0d0)
    gamma0(1) = (3.0d0/muz)*(dt(1)/GridSize_min)**2.0d0
	print*,"Step3.1 The computing of initial time step is finished..."
	
	allocate (EX_subloop(1:NX,1:NY+1,1:NZ+1,1:2), EY_subloop(1:NX+1,1:NY,1:NZ+1,1:2), EZ_subloop(1:NX+1,1:NY+1,1:NZ,1:2))
    allocate (HX_subloop(1:NX+1,1:NY,1:NZ,1:2), HY_subloop(1:NX,1:NY+1,1:NZ,1:2), HZ_subloop(1:NX,1:NY,1:NZ+1,1:2))
	EX_subloop = 0.0d0
    EY_subloop = 0.0d0
    EZ_subloop = 0.0d0
    HX_subloop = 0.0d0
    HY_subloop = 0.0d0
    HZ_subloop = 0.0d0
	!【3.2】求初始场
    call Sub_InitialField(EX_subloop, EY_subloop, EZ_subloop, HX_subloop, HY_subloop, HZ_subloop)
	deallocate(EX_subloop,EY_subloop,EZ_subloop,HX_subloop,HY_subloop,HZ_subloop)
	
    !【4】将EX EY EZ去除边界组装成W_E
    do xi = 1,NX
        do zi = 2,NZ
            do yi = 2,NY
                beta = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                W_E(beta) = EX(xi,yi,zi,1)
            enddo
        enddo
    enddo
    do yi = 1,NY
        do xi = 2,NX
            do zi = 2,NZ
                beta = n_ex+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                W_E(beta) = EY(xi,yi,zi,1)
            enddo
        enddo
    enddo
    do zi = 1,NZ
        do yi = 2,NY
            do xi = 2,NX
                beta = n_ex+n_ey+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                W_E(beta) = EZ(xi,yi,zi,1)
            enddo
        enddo
	enddo
	
    DBZ_Rx(1) = (EX(XS,YS+1,ZS+1,1)-EX(XS,YS,ZS+1,1))/dy(YS)-(EY(XS+1,YS,ZS+1,1)-EY(XS,YS,ZS+1,1))/dx(XS)
	
    !【5】生成一个通用的不含与时间相关的系数的稀疏矩阵（可用于装配最终的系数矩阵）
    call Sub_AssembleStencil_A(matrix_A)
	
    !【6】时域循环---------------------------------------------------------------------------------
    dt_min = dt(1)
    n = 1
	
    r_adapt = 10.0d0
    alpha_safe = 0.45d0
	lambda_min = 1.5d0
	omega = 1.0d-5
    lambda_adapt(1) = 1.0d0
    r_bzt(1) = 0.0d0
	
    ! 记录开始时间
    call system_clock(count_rate=count_rate)
    call system_clock(count=count_start)
    do while (t(n) < time_total)
        n = n+1
        t(n) = t(n-1)+dt(n-1)
		
        !【6.1】计算时间相关的系数向量 a_0,a_1--------------------------------------------------
        call system_clock(count_rate=count_rate_part1)
        call system_clock(count=count_start_part1)
        call Sub_Coefficients_a0a1(dt(n-1),gamma0(n-1))
        call system_clock(count=count_end_part1)
		time_part1 = time_part1 + real(count_end_part1 - count_start_part1) / real(count_rate_part1)
		
        !【6.2】组装完整的右端项----------------------------------------------------------------
		call system_clock(count_rate=count_rate_part2)
        call system_clock(count=count_start_part2)
        call Sub_Assemble_rhs(dt(n-1), matrix_A, F)
        call system_clock(count=count_end_part2)
		time_part2 = time_part2 + real(count_end_part2 - count_start_part2) / real(count_rate_part2)
        
        !【6.3】求解线性代数方程组--------------------------------------------------------------
        itmax = 100
        W_E1 = W_E
        !call  BiCGSTAB_mv( matvec, F, W_E1, eps1, ndof, itmax)    !显式生成了系数矩阵A_left的时候可以调用此函数
		call system_clock(count_rate=count_rate_part3)
        call system_clock(count=count_start_part3)
        call BiCGSTAB_param(mat_vec, F, W_E1, eps1, ndof, itmax, dt(n-1))   !Matrix-free且带参数的BicgStab函数
        call system_clock(count=count_end_part3)
		time_part3 = time_part3 + real(count_end_part3 - count_start_part3) / real(count_rate_part3)
        
        iter_n(n-1) = itmax

        !【6.4】将W_E拆分成EX,EY,EZ三个矩阵
        do xi = 1,NX
            do zi = 2,NZ
                beta = (zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                EX(xi,2:NY,zi,1) = W_E(beta+1:beta+(NY-1))
                EX(xi,2:NY,zi,2) = W_E1(beta+1:beta+(NY-1))
            enddo
        enddo
        do yi = 1,NY
            do xi = 2,NX
                beta = n_ex+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                EY(xi,yi,2:NZ,1) = W_E(beta+1:beta+(NZ-1))
                EY(xi,yi,2:NZ,2) = W_E1(beta+1:beta+(NZ-1))
            enddo
        enddo
        do zi = 1,NZ
            do yi = 2,NY
                beta = n_ex+n_ey+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                EZ(2:NX,yi,zi,1) = W_E(beta+1:beta+(NX-1))
                EZ(2:NX,yi,zi,2) = W_E1(beta+1:beta+(NX-1))
            enddo
		enddo
		
        !【6.5】计算磁场
        call Sub_Calculate_Magnetic(dt(n-1))
		
        !【6.6】计算感应电动势
        DBZ_Rx(n) = (EX(XS,YS+1,ZS+1,2)-EX(XS,YS,ZS+1,2))/dy(YS)-(EY(XS+1,YS,ZS+1,2)-EY(XS,YS,ZS+1,2))/dx(XS)
        
        !【6.7】计算下一时间步的自适应时间步长
        dt_min = alpha*GridSize_min*sqrt(muz*sig_min*t(n)/6.0d0)
        r_bzt(n) = abs(DBZ_Rx(n)-DBZ_Rx(n-1))/(abs(I_s)*dt(n-1))
		if (t(n) < omega .OR. r_bzt(n) >= r_adapt) then
			lambda_adapt(n) = lambda_min
		else
			lambda_upper = lambda_adapt(n-1) + 1.0d0
			r_cut = r_adapt*EXP(-LOG(10.0d0)*LOG(lambda_upper)/alpha_safe)
			if (r_bzt(n) <= r_cut) then
				lambda_candidate = lambda_upper
			else
				lambda_candidate = exp(alpha_safe*log10(r_adapt/r_bzt(n)))
			endif
			lambda_adapt(n) = max(lambda_min, min(lambda_candidate, lambda_upper))
		endif
		dt(n) = lambda_adapt(n)*dt_min
		gamma0(n) = (3.0d0/muz)*((dt(n))/GridSize_min)**2.0d0

        W_E = W_E1
        HX(:,:,:,1) = HX(:,:,:,2)
        HY(:,:,:,1) = HY(:,:,:,2)
        HZ(:,:,:,1) = HZ(:,:,:,2)

        if (MOD(n,1000)==0) then
            print*,n
        end if
    enddo
    n_stop = n

    ! 记录结束时间
    call system_clock(count=count_end)

    print *, 'Step5: Iteration complete!!!'
    iter_avg = 0
    do n = 1,n_stop-1
        iter_avg = iter_avg+iter_n(n)
    enddo
    iter_avg = iter_avg/(n_stop-1)

    ! 计算运行时间（秒）
    elapsed_time = real(count_end - count_start) / real(count_rate)

    print *, "Elapsed time (wall-clock):", elapsed_time, "seconds"

    open(11,file = 'Data/Run_time_CN_Adapt.txt',status='replace',action='write')
    write(11,*) 'Elapsed time (wall-clock) for iteration: ',elapsed_time,'seconds.'
    write(11,*) 'The max number of time_iteration is n_stop=  ',n_stop
	write(11,*) 'The max number of unknowns is ndof=  ',ndof
    write(11,'(A,1X,F9.2)') 'The avg number of iteration is iter_avg=  ',iter_avg
	write(11,'(A,1X,I4)') 'The Max number of iteration is iter_max_location=  ',maxloc(iter_n(1:n_stop-1), dim=1)
	write(11,'(A,1X,I4)') 'The Max number of iteration is iter_max=  ',maxval(iter_n(1:n_stop-1))
	
	write(11,*) 'Time for part 1——Sub_Coefficients_a0a1: ',time_part1,'seconds.'
	write(11,*) 'Time for part 2——Sub_Assemble_rhs:  ',time_part2,'seconds.'
	write(11,*) 'Time for part 3——BiCGSTAB_param: ',time_part3,'seconds.'
    
    close(11)

    open(14,file='Data/t_dt_CN_Adapt.txt',status='replace',action='write')
    do n = 1, n_stop
        write(14, '(3ES16.8)') t(n), dt(n), gamma0(n)
    end do
    close(14)
	
    allocate (Bz_t_analytical(n_stop), error_relative(n_stop))
	call Sub_Analytical_bzt(Bz_t_analytical, error_relative, DBZ_Rx, t)
    open(15,file = 'Data/DBZ_DT_CN_Adapt.txt',STATUS='replace',access = 'sequential')
    do n = 1, n_stop
        write(15, '(3ES16.8)') DBZ_Rx(n), Bz_t_analytical(n), error_relative(n)
    end do
    close(15)
    deallocate (Bz_t_analytical, error_relative)
	
	open(16,file='Data/Iter_linear_Adapt.txt',status='replace',action='write')
    do n = 1, n_stop-1
        write(16, '(I4)') iter_n(n)
    end do
    close(16)
	
	open(17,file='Data/lambda_Adapt.txt',status='replace',action='write')
    do n = 1, n_stop
        write(17, '(F8.2)') lambda_adapt(n)
    end do
    close(17)
	
	
    info = MKL_SPARSE_DESTROY(matrix_A)
    deallocate(dx,dy,dz)
    deallocate(dx_c,dy_c,dz_c)
    deallocate(sig)
    deallocate(HX,HY,HZ,EX,EY,EZ)
    deallocate(W_E,W_E1)
    deallocate(F)
    deallocate(a0,a1)

    deallocate (t, dt, DBZ_Rx, gamma0, iter_n, r_bzt, lambda_adapt)

	contains
	
	
    subroutine mat_vec(y, x, dt_sub)
    real*8, intent(in) :: dt_sub
    real*8, intent(in) :: x(:)
    real*8, intent(out) :: y(:)

    TYPE(MATRIX_DESCR) :: descrA
    integer status

    descrA%TYPE = SPARSE_MATRIX_TYPE_GENERAL
    descrA%MODE = SPARSE_FILL_MODE_UPPER
    descrA%DIAG = SPARSE_DIAG_NON_UNIT 

    !Matrix-free 方式更高效！不显式生成左端系数矩阵，直接根据 matrix_A 及左端矩阵结构，计算矩阵向量乘
    status = mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0d0, matrix_A, descrA, x, 0.0d0, y)
    y = y*a1
    y = x + dt_sub/(2*muz)*y

    end subroutine mat_vec

    EndSubroutine Sub_Iteration

    
    
    Subroutine Sub_Assemble_rhs(dt_sub, matrix_A, F)
    real*8, intent(in) :: dt_sub
    real*8, intent(inout) :: F(:)
    TYPE(SPARSE_MATRIX_T), intent(in) :: matrix_A
    
    real*8::a2
    integer :: stat
    real*8,allocatable :: F1(:)
    
    TYPE(MATRIX_DESCR) :: descrA
    descrA%TYPE = SPARSE_MATRIX_TYPE_GENERAL
    descrA%MODE = SPARSE_FILL_MODE_UPPER
    descrA%DIAG = SPARSE_DIAG_NON_UNIT

    allocate(F1(ndof))
    a2 = dt_sub/(2*muz)
    !*****************************************************************************************************
    call Assemble_F0(F)
   
    stat = mkl_sparse_d_mv(SPARSE_OPERATION_NON_TRANSPOSE, 1d0, matrix_A, descrA, W_E, 0d0, F1)
    F1 = F1*a2*a1
    F = a0*W_E - F1 + F   
    !*****************************************************************************************************
    
    deallocate(F1)
    endSubroutine Sub_Assemble_rhs

       
    SubRoutine Assemble_F0(F)
    real*8, intent(inout) :: F(:)

    !给出方程组右端第三项的向量

    integer::xi,yi,zi                   ! Temporary loop variables.
    integer::m,n,beta,status            ! Temporary loop variables.

    m = (NY-1)*(NZ-1)*NX
    n = (NZ-1)*(NX-1)*NY

    ! 2a1*（D_y Hz-D_z Hy）
    do xi = 1,NX
        do zi = 2,NZ
            do yi = 2,NY
                beta = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                F(beta) = 2*a1(beta)*((HZ(xi,yi,zi,1)-HZ(xi,yi-1,zi,1))/dy_c(yi-1)-(HY(xi,yi,zi,1)-HY(xi,yi,zi-1,1))/dz_c(zi-1))
            enddo
        enddo
    enddo

    ! 2a1*（D_z Hx-D_x Hz）
    do yi = 1,NY
        do xi = 2,NX
            do zi = 2,NZ
                beta = m+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                F(beta) = 2*a1(beta)*((HX(xi,yi,zi,1)-HX(xi,yi,zi-1,1))/dz_c(zi-1)-(HZ(xi,yi,zi,1)-HZ(xi-1,yi,zi,1))/dx_c(xi-1))
            enddo
        enddo
    enddo

    ! 2a1*（D_x Hy-D_y Hx）
    do zi = 1,NZ
        do yi = 2,NY
            do xi = 2,NX
                beta = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                F(beta) = 2*a1(beta)*((HY(xi,yi,zi,1)-HY(xi-1,yi,zi,1))/dx_c(xi-1)-(HX(xi,yi,zi,1)-HX(xi,yi-1,zi,1))/dy_c(yi-1))
            enddo
        enddo
    enddo

    endsubroutine Assemble_F0

    Subroutine Sub_AssembleStencil_A(matrix_A)
    TYPE(SPARSE_MATRIX_T), intent(inout) :: matrix_A

    integer, allocatable::sparse_x(:)
    integer, allocatable::sparse_y(:)
    real*8, allocatable::sparse_value(:)

    !生成一个通用的不含与时间相关的系数的稀疏矩阵COO格式（sparse_value按行排序）
    !（可用于装配最终的系数矩阵）
    !等同于MATLAB中的cn_matric_A_assemble函数
    integer::xi,yi,zi                   ! Temporary loop variables.
    integer::m,n,beta,temp,stat                   ! Temporary loop variables.
    TYPE(SPARSE_MATRIX_T) :: matrix_B

    m = (NY-1)*(NZ-1)*NX
    n = (NZ-1)*(NX-1)*NY
    beta = 1

    allocate (sparse_x(nnz), sparse_y(nnz), sparse_value(nnz))

    !【1】******************part1: -a1*a2*D_2y EX and part2: -a1*a2*D_2z EX****************
    do xi = 1,NX
        do zi = 2,NZ
            do yi = 2,NY
                temp = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                if (yi .EQ. 2) then
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp+1
                    sparse_value(beta) = (1/dy_c(1))*(1/dy(1)+1/dy(2))+(1/dz_c(zi-1))*(1/dz(zi-1)+1/dz(zi))
                    sparse_value(beta+1) = -(1/dy_c(1))*(1/dy(2))
                    beta = beta+2;
                elseif (yi .EQ. NY) then
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp-1
                    sparse_value(beta) = (1/dy_c(NY-1))*(1/dy(NY-1)+1/dy(NY))+(1/dz_c(zi-1))*(1/dz(zi-1)+1/dz(zi))
                    sparse_value(beta+1) = -(1/dy_c(NY-1))*(1/dy(NY-1))
                    beta = beta+2
                else
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_x(beta+2) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp-1
                    sparse_y(beta+2) = temp+1
                    sparse_value(beta) = (1/dy_c(yi-1))*(1/dy(yi-1)+1/dy(yi))+(1/dz_c(zi-1))*(1/dz(zi-1)+1/dz(zi))
                    sparse_value(beta+1) = -(1/dy_c(yi-1))*(1/dy(yi-1))
                    sparse_value(beta+2) = -(1/dy_c(yi-1))*(1/dy(yi))
                    beta = beta+3
                endif
                if (zi .EQ. 2) then
                    sparse_x(beta) = temp
                    sparse_y(beta) = temp+(NY-1)
                    sparse_value(beta) = -(1/dz_c(1))*(1/dz(2))
                    beta = beta+1;
                elseif (zi .EQ. NZ) then
                    sparse_x(beta) = temp
                    sparse_y(beta) = temp-(NY-1)
                    sparse_value(beta) = -(1/dz_c(NZ-1))*(1/dz(NZ-1))
                    beta = beta+1
                else
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp-(NY-1)
                    sparse_y(beta+1) = temp+(NY-1)
                    sparse_value(beta) = -(1/dz_c(zi-1))*(1/dz(zi-1))
                    sparse_value(beta+1) = -(1/dz_c(zi-1))*(1/dz(zi))
                    beta = beta+2
                endif
            enddo
        enddo
    enddo
    !【1】*********************part3: a1*a2*D_xD_y ey*****************************
    ! xi=1
    do zi = 2,NZ
        do yi = 2,NY
            temp = (yi-1)+(zi-2)*(NY-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+(zi-1)+(yi-2)*(NX-1)*(NZ-1)
            sparse_y(beta+1) = m+(zi-1)+(yi-1)*(NX-1)*(NZ-1)
            sparse_value(beta) = -1/(dx(1)*dy_c(yi-1))
            sparse_value(beta+1) = 1/(dx(1)*dy_c(yi-1))

            beta = beta+2
        enddo
    enddo
    ! xi = 2:NX-1
    do xi = 2,NX-1
        do zi = 2,NZ
            do yi = 2,NY
                temp = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                sparse_x(beta) = temp
                sparse_x(beta+1) = temp
                sparse_x(beta+2) = temp
                sparse_x(beta+3) = temp
                sparse_y(beta) = m+(zi-1)+(xi-2)*(NZ-1)+(yi-2)*(NX-1)*(NZ-1)
                sparse_y(beta+1) = m+(zi-1)+(xi-1)*(NZ-1)+(yi-2)*(NX-1)*(NZ-1)
                sparse_y(beta+2) = m+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NX-1)*(NZ-1)
                sparse_y(beta+3) = m+(zi-1)+(xi-1)*(NZ-1)+(yi-1)*(NX-1)*(NZ-1)
                sparse_value(beta) = 1/(dx(xi)*dy_c(yi-1))
                sparse_value(beta+1) = -1/(dx(xi)*dy_c(yi-1))
                sparse_value(beta+2) = -1/(dx(xi)*dy_c(yi-1))
                sparse_value(beta+3) = 1/(dx(xi)*dy_c(yi-1))

                beta = beta+4
            enddo
        enddo
    enddo
    ! xi=NX
    do zi = 2,NZ
        do yi = 2,NY
            temp = (yi-1)+(zi-2)*(NY-1)+(NX-1)*(NY-1)*(NZ-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+(zi-1)+(NX-2)*(NZ-1)+(yi-2)*(NX-1)*(NZ-1)
            sparse_y(beta+1) = m+(zi-1)+(NX-2)*(NZ-1)+(yi-1)*(NX-1)*(NZ-1)
            sparse_value(beta) = 1/(dx(NX)*dy_c(yi-1))
            sparse_value(beta+1) = -1/(dx(NX)*dy_c(yi-1))

            beta = beta+2
        enddo
    enddo
    !【1】*************************part4: a1*a2*D_xD_z ez*************************************
    ! xi=1
    do zi = 2,NZ
        do yi = 2,NY
            temp = (yi-1)+(zi-2)*(NY-1);
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+n+1+(yi-2)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
            sparse_y(beta+1) = m+n+1+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
            sparse_value(beta) = -1/(dx(1)*dz_c(zi-1))
            sparse_value(beta+1) = 1/(dx(1)*dz_c(zi-1))

            beta = beta+2
        enddo
    enddo
    ! xi = 2:NX-1
    do xi = 2,NX-1
        do zi = 2,NZ
            do yi = 2,NY
                temp = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                sparse_x(beta) = temp
                sparse_x(beta+1) = temp
                sparse_x(beta+2) = temp
                sparse_x(beta+3) = temp
                sparse_y(beta) = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
                sparse_y(beta+1) = m+n+xi+(yi-2)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
                sparse_y(beta+2) = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                sparse_y(beta+3) = m+n+xi+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                sparse_value(beta) = 1/(dx(xi)*dz_c(zi-1))
                sparse_value(beta+1) = -1/(dx(xi)*dz_c(zi-1))
                sparse_value(beta+2) = -1/(dx(xi)*dz_c(zi-1))
                sparse_value(beta+3) = 1/(dx(xi)*dz_c(zi-1))

                beta = beta+4
            enddo
        enddo
    enddo
    ! xi=NX
    do zi =  2,NZ
        do yi = 2,NY
            temp = (yi-1)+(zi-2)*(NY-1)+(NX-1)*(NY-1)*(NZ-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+n+(NX-1)+(yi-2)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
            sparse_y(beta+1) = m+n+(NX-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
            sparse_value(beta) = 1/(dx(NX)*dz_c(zi-1))
            sparse_value(beta+1) = -1/(dx(NX)*dz_c(zi-1))

            beta = beta+2
        enddo
    enddo

    !【2】***********************part1: -a1*a2*D_2z ey and part2: -a1*a2*D_2x ey****************
    do yi = 1,NY
        do xi = 2,NX
            do zi = 2,NZ
                temp = m+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                if (zi .EQ. 2) then
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp+1
                    sparse_value(beta) = (1/(dz_c(1))*(1/dz(1)+1/dz(2)))+(1/dx_c(xi-1))*(1/dx(xi-1)+1/dx(xi))
                    sparse_value(beta+1) = -(1/(dz_c(1))*(1/dz(2)))
                    beta = beta+2;
                elseif (zi .EQ. NZ) then
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp-1
                    sparse_value(beta) = (1/dz_c(NZ-1))*(1/dz(NZ-1)+1/dz(NZ))+(1/dx_c(xi-1))*(1/dx(xi-1)+1/dx(xi))
                    sparse_value(beta+1) = -(1/dz_c(NZ-1))*(1/dz(NZ-1))
                    beta = beta+2
                else
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_x(beta+2) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp-1
                    sparse_y(beta+2) = temp+1
                    sparse_value(beta) = (1/dz_c(zi-1))*(1/dz(zi-1)+1/dz(zi))+(1/dx_c(xi-1))*(1/dx(xi-1)+1/dx(xi))
                    sparse_value(beta+1) = -(1/dz_c(zi-1))*(1/dz(zi-1))
                    sparse_value(beta+2) = -(1/dz_c(zi-1))*(1/dz(zi))
                    beta = beta+3
                endif
                if (xi .EQ. 2) then
                    sparse_x(beta) = temp
                    sparse_y(beta) = temp+(NZ-1)
                    sparse_value(beta) = -1/(dx_c(1)*dx(2))
                    beta = beta+1
                elseif (xi .EQ. NX) then
                    sparse_x(beta) = temp
                    sparse_y(beta) = temp-(NZ-1)
                    sparse_value(beta) = -1/(dx_c(NX-1)*dx(NX-1))
                    beta = beta+1
                else
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp+(NZ-1)
                    sparse_y(beta+1) = temp-(NZ-1)
                    sparse_value(beta) = -1/(dx_c(xi-1)*dx(xi))
                    sparse_value(beta+1) = -1/(dx_c(xi-1)*dx(xi-1))
                    beta = beta+2
                endif
            enddo
        enddo
    enddo
    !【2】*******************************part3: a1*a2*D_xD_y EX**********************************
    ! yi=1
    do xi = 2,NX
        do zi = 2,NZ
            temp = m+(zi-1)+(xi-2)*(NZ-1);
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = 1+(zi-2)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
            sparse_y(beta+1) = 1+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
            sparse_value(beta) = -1/(dx_c(xi-1)*dy(1))
            sparse_value(beta+1) = 1/(dx_c(xi-1)*dy(1))

            beta = beta+2
        enddo
    enddo
    ! yi=2:NY-1
    do yi = 2,NY-1
        do xi = 2,NX
            do zi = 2,NZ
                temp = m+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                sparse_x(beta) = temp
                sparse_x(beta+1) = temp
                sparse_x(beta+2) = temp
                sparse_x(beta+3) = temp
                sparse_y(beta) = (yi-1)+(zi-2)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
                sparse_y(beta+1) = yi+(zi-2)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
                sparse_y(beta+2) = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                sparse_y(beta+3) = yi+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                sparse_value(beta) = 1/(dx_c(xi-1)*dy(yi))
                sparse_value(beta+1) = -1/(dx_c(xi-1)*dy(yi))
                sparse_value(beta+2) = -1/(dx_c(xi-1)*dy(yi))
                sparse_value(beta+3) = 1/(dx_c(xi-1)*dy(yi))

                beta = beta+4
            enddo
        enddo
    enddo
    ! yi=NY
    do xi = 2,NX
        do zi = 2,NZ
            temp = m+(zi-1)+(xi-2)*(NZ-1)+(NY-1)*(NZ-1)*(NX-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = (NY-1)+(zi-2)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
            sparse_y(beta+1) = (NY-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
            sparse_value(beta) = 1/(dx_c(xi-1)*dy(NY))
            sparse_value(beta+1) = -1/(dx_c(xi-1)*dy(NY))

            beta = beta+2
        enddo
    enddo
    !【2】*******************************part4: a1*a2*D_yD_z ez********************************
    ! yi=1
    do xi = 2,NX
        do zi = 2,NZ
            temp = m+(zi-1)+(xi-2)*(NZ-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+n+(xi-1)+(zi-2)*(NX-1)*(NY-1)
            sparse_y(beta+1) = m+n+(xi-1)+(zi-1)*(NX-1)*(NY-1)
            sparse_value(beta) = -1/(dy(1)*dz_c(zi-1))
            sparse_value(beta+1) = 1/(dy(1)*dz_c(zi-1))

            beta = beta+2
        enddo
    enddo
    ! yi=2:NY-1
    do yi = 2,NY-1
        do xi = 2,NX
            do zi = 2,NZ
                temp = m+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                sparse_x(beta) = temp
                sparse_x(beta+1) = temp
                sparse_x(beta+2) = temp
                sparse_x(beta+3) = temp
                sparse_y(beta) = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
                sparse_y(beta+1) = m+n+(xi-1)+(yi-1)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
                sparse_y(beta+2) = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                sparse_y(beta+3) = m+n+(xi-1)+(yi-1)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                sparse_value(beta) = 1/(dy(yi)*dz_c(zi-1))
                sparse_value(beta+1) = -1/(dy(yi)*dz_c(zi-1))
                sparse_value(beta+2) = -1/(dy(yi)*dz_c(zi-1))
                sparse_value(beta+3) = 1/(dy(yi)*dz_c(zi-1))

                beta = beta+4
            enddo
        enddo
    enddo
    ! yi=NY
    do xi = 2,NX
        do zi = 2,NZ
            temp = m+(zi-1)+(xi-2)*(NZ-1)+(NY-1)*(NZ-1)*(NX-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+n+(xi-1)+(NY-2)*(NX-1)+(zi-2)*(NX-1)*(NY-1)
            sparse_y(beta+1) = m+n+(xi-1)+(NY-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
            sparse_value(beta) = 1/(dy(NY)*dz_c(zi-1))
            sparse_value(beta+1) = -1/(dy(NY)*dz_c(zi-1))

            beta = beta+2
        enddo
    enddo

    !【3】***********************part1: -a1*a2*D_2x ez and part2: -a1*a2*D_2y ez*********************
    do zi = 1,NZ
        do yi = 2,NY
            do xi = 2,NX
                temp = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                if (xi .EQ. 2) THEN
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp+1
                    sparse_value(beta) = (1/dx_c(1))*(1/dx(1)+1/dx(2))+(1/dy_c(yi-1))*(1/dy(yi-1)+1/dy(yi))
                    sparse_value(beta+1) = -1/(dx_c(1)*dx(2))
                    beta = beta+2
                elseif (xi .EQ. NX) THEN
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp-1
                    sparse_value(beta) = (1/dx_c(NX-1))*(1/dx(NX-1)+1/dx(NX))+(1/dy_c(yi-1))*(1/dy(yi-1)+1/dy(yi))
                    sparse_value(beta+1) = -1/(dx_c(NX-1)*dx(NX-1))
                    beta = beta+2
                else
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_x(beta+2) = temp
                    sparse_y(beta) = temp
                    sparse_y(beta+1) = temp-1
                    sparse_y(beta+2) = temp+1
                    sparse_value(beta) = (1/dx_c(xi-1))*(1/dx(xi-1)+1/dx(xi))+(1/dy_c(yi-1))*(1/dy(yi-1)+1/dy(yi))
                    sparse_value(beta+1) = -1/(dx_c(xi-1)*dx(xi-1))
                    sparse_value(beta+2) = -1/(dx_c(xi-1)*dx(xi))
                    beta = beta+3
                endIF
                if (yi .EQ. 2) THEN
                    sparse_x(beta) = temp
                    sparse_y(beta) = temp+(NX-1)
                    sparse_value(beta) = -1/(dy_c(1)*dy(2))
                    beta = beta+1
                elseif (yi .EQ. NY) THEN
                    sparse_x(beta) = temp
                    sparse_y(beta) = temp-(NX-1)
                    sparse_value(beta) = -1/(dy_c(NY-1)*dy(NY-1))
                    beta = beta+1
                else
                    sparse_x(beta) = temp
                    sparse_x(beta+1) = temp
                    sparse_y(beta) = temp+(NX-1)
                    sparse_y(beta+1) = temp-(NX-1)
                    sparse_value(beta) = -1/(dy_c(yi-1)*dy(yi))
                    sparse_value(beta+1) = -1/(dy_c(yi-1)*dy(yi-1))
                    beta = beta+2
                endIF
            enddo
        enddo
    enddo
    !【3】********************part3: a1*a2*D_xD_z EX*********************
    ! zi=1
    do yi = 2,NY
        do xi = 2,NX
            temp = m+n+(xi-1)+(yi-2)*(NX-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = (yi-1)+(xi-2)*(NY-1)*(NZ-1)
            sparse_y(beta+1) = (yi-1)+(xi-1)*(NY-1)*(NZ-1)
            sparse_value(beta) = -1/(dx_c(xi-1)*dz(1))
            sparse_value(beta+1) = 1/(dx_c(xi-1)*dz(1))

            beta = beta+2
        enddo
    enddo
    ! zi=2:NZ-1
    do zi = 2,NZ-1
        do yi = 2,NY
            do xi = 2,NX
                temp = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                sparse_x(beta) = temp
                sparse_x(beta+1) = temp
                sparse_x(beta+2) = temp
                sparse_x(beta+3) = temp
                sparse_y(beta) = (yi-1)+(zi-2)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
                sparse_y(beta+1) = (yi-1)+(zi-1)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
                sparse_y(beta+2) = (yi-1)+(zi-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                sparse_y(beta+3) = (yi-1)+(zi-1)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
                sparse_value(beta) = 1/(dx_c(xi-1)*dz(zi))
                sparse_value(beta+1) = -1/(dx_c(xi-1)*dz(zi))
                sparse_value(beta+2) = -1/(dx_c(xi-1)*dz(zi))
                sparse_value(beta+3) = 1/(dx_c(xi-1)*dz(zi))

                beta = beta+4
            enddo
        enddo
    enddo
    ! zi=NZ
    do yi = 2,NY
        do xi = 2,NX
            temp = m+n+(xi-1)+(yi-2)*(NX-1)+(NZ-1)*(NX-1)*(NY-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = (yi-1)+(NZ-2)*(NY-1)+(xi-2)*(NY-1)*(NZ-1)
            sparse_y(beta+1) = (yi-1)+(NZ-2)*(NY-1)+(xi-1)*(NY-1)*(NZ-1)
            sparse_value(beta) = 1/(dx_c(xi-1)*dz(NZ))
            sparse_value(beta+1) = -1/(dx_c(xi-1)*dz(NZ))

            beta = beta+2
        enddo
    enddo
    !【3】***************************part4: a1*a2*D_yD_z ey************************************
    ! zi=1
    do yi = 2,NY
        do xi = 2,NX
            temp = m+n+(xi-1)+(yi-2)*(NX-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+1+(xi-2)*(NZ-1)+(yi-2)*(NZ-1)*(NX-1)
            sparse_y(beta+1) = m+1+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
            sparse_value(beta) = -1/(dy_c(yi-1)*dz(1))
            sparse_value(beta+1) = 1/(dy_c(yi-1)*dz(1))

            beta = beta+2
        enddo
    enddo
    ! zi=2:NZ-1
    do zi = 2,NZ-1
        do yi = 2,NY
            do xi = 2,NX
                temp = m+n+(xi-1)+(yi-2)*(NX-1)+(zi-1)*(NX-1)*(NY-1)
                sparse_x(beta) = temp
                sparse_x(beta+1) = temp
                sparse_x(beta+2) = temp
                sparse_x(beta+3) = temp
                sparse_y(beta) = m+(zi-1)+(xi-2)*(NZ-1)+(yi-2)*(NZ-1)*(NX-1)
                sparse_y(beta+1) = m+zi+(xi-2)*(NZ-1)+(yi-2)*(NZ-1)*(NX-1)
                sparse_y(beta+2) = m+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                sparse_y(beta+3) = m+zi+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
                sparse_value(beta) = 1/(dz(zi)*dy_c(yi-1))
                sparse_value(beta+1) = -1/(dz(zi)*dy_c(yi-1))
                sparse_value(beta+2) = -1/(dz(zi)*dy_c(yi-1))
                sparse_value(beta+3) = 1/(dz(zi)*dy_c(yi-1))

                beta = beta+4
            enddo
        enddo
    enddo
    ! zi=NZ
    do yi = 2,NY
        do xi = 2,NX
            temp = m+n+(xi-1)+(yi-2)*(NX-1)+(NZ-1)*(NX-1)*(NY-1)
            sparse_x(beta) = temp
            sparse_x(beta+1) = temp
            sparse_y(beta) = m+(NZ-1)+(xi-2)*(NZ-1)+(yi-2)*(NZ-1)*(NX-1)
            sparse_y(beta+1) = m+(NZ-1)+(xi-2)*(NZ-1)+(yi-1)*(NZ-1)*(NX-1)
            sparse_value(beta) = 1/(dy_c(yi-1)*dz(NZ))
            sparse_value(beta+1) = -1/(dy_c(yi-1)*dz(NZ))

            beta = beta+2
        enddo
    enddo

    !【COO--COO内部句柄--CSR内部句柄】
    stat = MKL_SPARSE_D_CREATE_COO(matrix_B,SPARSE_INDEX_BASE_ONE,ndof,ndof,nnz,sparse_x,sparse_y,sparse_value)
    stat = MKL_SPARSE_CONVERT_CSR(matrix_B,SPARSE_OPERATION_NON_TRANSPOSE,matrix_A)

    !output：matrix_A--最终系数矩阵CSR内部句柄形式

    deallocate(sparse_x,sparse_y,sparse_value)

    print*,"Step4. Assembling coefficient matrix A is finished..."

    EndSubroutine Sub_AssembleStencil_A

    Subroutine Sub_Coefficients_a0a1(dt_sub,gamma0_sub)
    !计算稀疏系数矩阵A每一行乘以的系数a1，以及右端系数矩阵每一行要＋的系数a0，都与坐标相关
    integer::xi,yi,zi                   ! Temporary loop variables.
    integer::temp                   ! Temporary loop variables.
    real*8::sig_0
    real*8, intent(in) :: dt_sub, gamma0_sub
    
    real*8 gamma02
    integer Nxy, Nyz, Nxz
    
    Nxy = (NX-1)*(NY-1)
    Nyz = (NY-1)*(NZ-1)
    Nxz = (NZ-1)*(NX-1)
    
    gamma02 =  2*gamma0_sub

    !对EX(i+1/2,j,k)
    do xi = 1,NX
        do zi = 2,NZ
            do yi = 2,NY
                temp = (yi-1)+(zi-2)*(NY-1)+(xi-1)*Nyz
                sig_0 = sig(xi,yi,zi-1)*dy(yi)*dz(zi-1)+sig(xi,yi-1,zi-1)*dy(yi-1)*dz(zi-1)+sig(xi,yi,zi)*dy(yi)*dz(zi)+sig(xi,yi-1,zi)*dy(yi-1)*dz(zi)
                sig_0 = sig_0/(4*dy_c(yi-1)*dz_c(zi-1))
                a0(temp) = (gamma02-sig_0*dt_sub)/(gamma02+sig_0*dt_sub)
                a1(temp) = dt_sub/(gamma02+sig_0*dt_sub)
            enddo
        enddo
    enddo
    !对Ey(i,j+1/2,k)
    do yi = 1,NY
        do xi = 2,NX
            do zi = 2,NZ
                temp = n_EX+(zi-1)+(xi-2)*(NZ-1)+(yi-1)*Nxz
                sig_0 = sig(xi-1,yi,zi)*dx(xi-1)*dz(zi)+sig(xi,yi,zi-1)*dx(xi)*dz(zi-1)+sig(xi,yi,zi)*dx(xi)*dz(zi)+sig(xi-1,yi,zi-1)*dx(xi-1)*dz(zi-1)
                sig_0 = sig_0/(4*dx_c(xi-1)*dz_c(zi-1))
                a0(temp) = (gamma02-sig_0*dt_sub)/(gamma02+sig_0*dt_sub)
                a1(temp) = dt_sub/(gamma02+sig_0*dt_sub)
            enddo
        enddo
    enddo
    !对Ez(i,j,k+1/2)
    do zi = 1,NZ
        do yi = 2,NY
            do xi = 2,NX
                temp = n_EX+n_ey+(xi-1)+(yi-2)*(NX-1)+(zi-1)*Nxy
                sig_0 = sig(xi-1,yi,zi)*dx(xi-1)*dy(yi)+sig(xi-1,yi-1,zi)*dx(xi-1)*dy(yi-1)+sig(xi,yi,zi)*dx(xi)*dy(yi)+sig(xi,yi-1,zi)*dx(xi)*dy(yi-1)
                sig_0 = sig_0/(4*dx_c(xi-1)*dy_c(yi-1))
                a0(temp) = (gamma02-sig_0*dt_sub)/(gamma02+sig_0*dt_sub)
                a1(temp) = dt_sub/(gamma02+sig_0*dt_sub)
            enddo
        enddo
    enddo

    !print*,"Step6(1). Calculate coefficients a0 and a1..."

    endsubroutine Sub_Coefficients_a0a1

    Subroutine Sub_InitialField(EX_subloop, EY_subloop, EZ_subloop, HX_subloop, HY_subloop, HZ_subloop)
	
	real*8, intent(inout)::EX_subloop(:,:,:,:), EY_subloop(:,:,:,:), EZ_subloop(:,:,:,:), HX_subloop(:,:,:,:), HY_subloop(:,:,:,:), HZ_subloop(:,:,:,:)
	
    integer::i,j,ii,jj            ! Temporary loop variables.
	

    print*,"Initial field is calculating..."
    L_subloop = GridSize_min
    L_loop = L_subloop*SourceGridNum
    do i = 1,SourceGridNum
        do j = 1,SourceGridNum
            ! Calculate the coordinates of subloop centers:
            ii = XS-(SourceGridNum-1)/2+(i-1)
            subloop_x = coordinate_x(ii)+L_subloop/2.0d0
            jj = YS-(SourceGridNum-1)/2+(j-1)
            subloop_y = coordinate_y(jj)+L_subloop/2.0d0

            ! Calculate the subloop initial field:
            call Sub_InitialField_SubLoop(EX_subloop, EY_subloop, EZ_subloop, HX_subloop, HY_subloop, HZ_subloop)
            ! Superimpose the subloop initial field:
            EX = EX+EX_subloop
            EY = EY+EY_subloop
            EZ = EZ+EZ_subloop
            HX = HX+HX_subloop
            HY = HY+HY_subloop
            HZ = HZ+HZ_subloop
        end do
    end do
    print*,"Step3.2 Initial field calculation finished..."
    
    deallocate(coordinate_x,coordinate_y,coordinate_z)

    EndSubroutine Sub_InitialField


    Subroutine Sub_InitialField_SubLoop(EX_subloop, EY_subloop, EZ_subloop, HX_subloop, HY_subloop, HZ_subloop)
    !计算每一个小回线圈的在各个位置的电磁场
	
	real*8, intent(inout)::EX_subloop(:,:,:,:), EY_subloop(:,:,:,:), EZ_subloop(:,:,:,:), HX_subloop(:,:,:,:), HY_subloop(:,:,:,:), HZ_subloop(:,:,:,:)

    integer::i,j,k                   ! Temporary loop variables.
    real*8::coord_x,coord_y,coord_z ! Coordinates of the node.
    real*8::coord_r                 ! Distance between the grid node and Tx center.
    real*8::u, temp                       ! Temporary variable used to calculate initial field.
    real*8::initialfield_sig		 ! The conductivity used to calculate initial field.
    real*8::M                       ! Tx magnetic moment.

    initialfield_sig = 0.01    !设置初始场电导率
    M = I_s*L_subloop*L_subloop            !电流1A时的磁矩
    temp = sqrt(2.0d0*pi*initialfield_sig/(1.0d7*t0))

    ! Calculate subloop initial field EX:
    do k = 2,NZ
        do j = 2,NY
            do i = 1,NX
                coord_x = coordinate_x(i)+dx(i)/2-subloop_x    !感觉应该做减法，求出点到子线圈中心的距离
                coord_y = coordinate_y(j)-subloop_y
                coord_z = coordinate_z(k)
                coord_r = sqrt(coord_x**2+coord_y**2+coord_z**2)
                u = coord_r*temp
                EX_subloop(i,j,k,1) = -(sqrt(2.0d0/pi)*M*coord_y*(u/coord_r)**5 &
                    &				/(4.0d0*pi*initialfield_sig*exp(u**2/2.0d0)))
            end do
        end do
    end do
    ! Calculate subloop initial field Ey:
    do k = 2,NZ
        do j = 1,NY
            do i = 2,NX
                coord_x = coordinate_x(i)-subloop_x
                coord_y = coordinate_y(j)+dy(j)/2-subloop_y
                coord_z = coordinate_z(k)
                coord_r = sqrt(coord_x**2+coord_y**2+coord_z**2)
                u = coord_r*temp
                EY_subloop(i,j,k,1) = sqrt(2.0d0/pi)*M*coord_x*(u/coord_r)**5 &
                    &                /(4.0d0*pi*initialfield_sig*exp(u**2/2.0d0))
            end do
        end do
    end do
    ! Calculate subloop initial field Ez:
    EZ_subloop(2:NX,2:NY,1:NZ,1) = 0.0d0
    ! Calculate subloop initial field HX:
    do k = 1,NZ
        do j = 1,NY
            do i = 1,NX+1
                coord_x = coordinate_x(i)-subloop_x
                coord_y = coordinate_y(j)+dy(j)/2-subloop_y
                coord_z = coordinate_z(k)+dz(k)/2
                coord_r = sqrt(coord_x**2+coord_y**2+coord_z**2)
                u = coord_r*temp
                HX_subloop(i,j,k,1) = (M*coord_z*coord_x)             &
                    &                /(4.0d0*pi*coord_r**5)*(3.0d0*erf(u/sqrt(2.0d0))-sqrt(2.0d0/pi)    &
                    &                *u*(3.0d0+u**2)/exp(u**2/2.0d0))
            end do
        end do
    end do
    ! Calculate subloop initial field Hy:
    do k = 1,NZ
        do j = 1,NY+1
            do i = 1,NX
                coord_x = coordinate_x(i)+dx(i)/2-subloop_x
                coord_y = coordinate_y(j)-subloop_y
                coord_z = coordinate_z(k)+dz(k)/2
                coord_r = sqrt(coord_x**2+coord_y**2+coord_z**2)
                u = coord_r*temp
                HY_subloop(i,j,k,1) = M*coord_z*coord_y             &
                    &                /(4.0d0*pi*coord_r**5)*(3.0d0*erf(u/sqrt(2.0d0))-sqrt(2.0d0/pi)    &
                    &                *u*(3.0d0+u**2)/exp(u**2/2.0d0))
            end do
        end do
    end do
    ! Calculate subloop initial field HZ:
    do k = 1,NZ+1
        do j = 1,NY
            do i = 1,NX
                coord_x = coordinate_x(i)+dx(i)/2-subloop_x
                coord_y = coordinate_y(j)+dy(j)/2-subloop_y
                coord_z = coordinate_z(k)
                coord_r = sqrt(coord_x**2+coord_y**2+coord_z**2)
                u = coord_r*temp
                if (coord_r < 0.001*dz(ZS)) then
                    coord_r = 0.001*dz(ZS) ! Avoid singularity.
                end if
                HZ_subloop(i,j,k,1) = M/(4.0d0*pi*coord_r**5)             &
                    &                *((2.0d0*coord_z**2-coord_x**2-coord_y**2)*erf(u/sqrt(2.0d0))      &
                    &                -(2.0d0*coord_z**2-(coord_x**2+coord_y**2)*(1.0d0+u**2)) &
                    &                *u*sqrt(2.0d0/pi)/exp(u**2/2.0d0))
            end do
        end do
    end do

    endSubroutine Sub_InitialField_SubLoop

    Subroutine Sub_Calculate_Magnetic(dt_sub)
    !input: EX, EY, EZ, HX, HY, HZ, NX, NY, NZ, dx, dy, dz, dt(n-1)
    !output: HX, HY, HZ

    real*8, intent(in) :: dt_sub
    real*8::a2
    integer ::xi, yi, zi

    a2 = dt_sub/(2*muz)
    do zi = 1,NZ
        do yi = 1,NY
            do xi = 2,NX
                HX(xi,yi,zi,2) = HX(xi,yi,zi,1)+a2*((EY(xi,yi,zi+1,1)-EY(xi,yi,zi,1))/dz(zi)+(EY(xi,yi,zi+1,2)-EY(xi,yi,zi,2))/dz(zi) &
                    &        -(EZ(xi,yi+1,zi,1)-EZ(xi,yi,zi,1))/dy(yi)-(EZ(xi,yi+1,zi,2)-EZ(xi,yi,zi,2))/dy(yi))
            enddo
        enddo
    enddo
    do zi = 1,NZ
        do yi = 2,NY
            do xi = 1,NX
                HY(xi,yi,zi,2) = HY(xi,yi,zi,1)+a2*((EZ(xi+1,yi,zi,2)-EZ(xi,yi,zi,2))/dx(xi)+(EZ(xi+1,yi,zi,1)-EZ(xi,yi,zi,1))/dx(xi) &
                    &        -(EX(xi,yi,zi+1,1)-EX(xi,yi,zi,1))/dz(zi)-(EX(xi,yi,zi+1,2)-EX(xi,yi,zi,2))/dz(zi))
            enddo
        enddo
    enddo
    !直接由div(b)=0空间离散，根据bx和by的值求bz的值
    !一般从底部边界开始，向上逐层计算bz
    do zi=NZ,ZS+1,-1
        do xi=1,NX
            do yi=1,NY
                HZ(xi,yi,zi,2)=HZ(xi,yi,zi+1,2)+ &
                    &      dz(zi)*((HX(xi+1,yi,zi,2)-HX(xi,yi,zi,2))/dx(xi)+(HY(xi,yi+1,zi,2)-HY(xi,yi,zi,2))/dy(yi))
            enddo
        enddo
    enddo
    do zi=1,ZS-1
        do yi=1,NY
            do xi=1,NX
                HZ(xi,yi,zi+1,2)=HZ(xi,yi,zi,2)- &
                    &      dz(zi)*((HX(xi+1,yi,zi,2)-HX(xi,yi,zi,2))/dx(xi)+(HY(xi,yi+1,zi,2)-HY(xi,yi,zi,2))/dy(yi))
            enddo
        enddo
    enddo

    EndSubroutine Sub_Calculate_Magnetic

    Subroutine Sub_AllocateParameters
    !为参数分配内存

    allocate (dx(1:NX))
    allocate (dy(1:NY))
    allocate (dz(1:NZ))
    allocate (dx_c(1:NX-1))
    allocate (dy_c(1:NY-1))
    allocate (dz_c(1:NZ-1))
    allocate (coordinate_x(1:NX+1))
    allocate (coordinate_y(1:NY+1))
    allocate (coordinate_z(1:NZ+1))

    allocate (sig(1:NX,1:NY,1:NZ))
    allocate (EX(1:NX,1:NY+1,1:NZ+1,1:2))
    allocate (EY(1:NX+1,1:NY,1:NZ+1,1:2))
    allocate (EZ(1:NX+1,1:NY+1,1:NZ,1:2))
    allocate (W_E(1:ndof))
    allocate (W_E1(1:ndof))

    allocate (HX(1:NX+1,1:NY,1:NZ,1:2))
    allocate (HY(1:NX,1:NY+1,1:NZ,1:2))
    allocate (HZ(1:NX,1:NY,1:NZ+1,1:2))

    EX = 0.0d0
    EY = 0.0d0
    EZ = 0.0d0
    HX = 0.0d0
    HY = 0.0d0
    HZ = 0.0d0

    allocate (a0(1:ndof))
    allocate (a1(1:ndof))

	EndSubroutine Sub_AllocateParameters

	
	
	
	Subroutine Sub_Analytical_bzt(Bz_t_analytical, error_relative, DBZ_Rx, t)
    !计算解析解，以便与用CN_FDTD方法进行三维瞬变电磁正演的数值解进行对比，求相对误差

	real*8, intent(inout)::Bz_t_analytical(:), error_relative(:)
	real*8, intent(in)::DBZ_Rx(:), t(:)
    integer::i           ! Temporary loop variables.
    real*8::L, I_analytical, r, sig_analytical
    real*8,allocatable::t_analytical(:), u(:), phi(:), error_absolute(:)
    
    allocate(t_analytical(1:n_stop), u(1:n_stop), phi(1:n_stop), error_absolute(1:n_stop))
    
    L = GridSize_min*SourceGridNum
    r = sqrt((L**2)/pi)
    sig_analytical = 0.01
    I_analytical = I_s

    t_analytical(1:n_stop) = t(1:n_stop)
    
    do i = 1,n_stop
        u(i) = r*sqrt((muz*sig_analytical)/(2*t_analytical(i)))
        phi(i) = erf(u(i)/sqrt(2.0d0))
        Bz_t_analytical(i) = ((3*I_analytical)/(r**3*sig_analytical))*(phi(i)-sqrt(2.0d0/pi)*u(i)*exp(-0.5*(u(i)**2))*(1.0d0+(1.0d0/3.0d0)*(u(i)**2)))
    enddo
    error_absolute = abs(abs(Bz_t_analytical(1:n_stop))-abs(DBZ_Rx(1:n_stop)))
    error_relative = (error_absolute/Bz_t_analytical(1:n_stop))*100
    deallocate(t_analytical, u, phi,error_absolute)

    EndSubroutine Sub_Analytical_bzt

    end module