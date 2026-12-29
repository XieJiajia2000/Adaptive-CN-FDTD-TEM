    include 'mkl_pardiso.f90'

    module lin_solver
    use mkl_pardiso
    use mkl_spblas
    use ifport
    USE, INTRINSIC :: ISO_C_BINDING
    implicit none

    integer, parameter :: dp = kind(1.0d0), max_iter = 100
    real(dp), parameter :: eps = 1.0e-12_dp, ssor_omega_cg = 1.8, ssor_omega_bicg = 1.75

    contains

    subroutine system_mem_usage(valueRSS)
    implicit none
    integer, intent(out) :: valueRSS

    character(len=200):: filename=' '
    character(len=80) :: line
    character(len=8)  :: pid_char=' '
    integer :: pid
    logical :: ifxst

    valueRSS=-1    ! return negative number if not found

    !--- get process ID

    pid=getpid()
    write(pid_char,'(I8)') pid
    filename='/proc/'//trim(adjustl(pid_char))//'/status'

    !--- read system file

    inquire (file=filename,exist=ifxst)
    if (.not.ifxst) then
        write (*,*) 'system file does not exist'
        return
    endif

    open(unit=100, file=filename, action='read')
    do
        read (100,'(a)',end=120) line
        if (line(1:6).eq.'VmRSS:') then
            read (line(7:),*) valueRSS
            exit
        endif
    enddo
120 continue
    close(100)

    return
    end subroutine system_mem_usage

    !------------------------------------------------------------------------
    subroutine getl (n,a,ja,ia,ao,jao,iao)
    integer ind, n, ja(*), iao(*), jao(*)
    integer temp, ia(*)
    real*8 a(*), ao(*)
    ! this subroutine extracts the lower triangular part of a sparse matrix stored in csr format

    integer, dimension(n) :: diag
    integer i, j

    do i=1,n
        do j=Ia(i),Ia(i+1)-1
            if (i==Ja(j)) then
                diag(i) = j
                exit
            endif
        enddo
    enddo

    iao(1) = 1
    do i=1,n
        temp = diag(i) - Ia(i) + 1
        iao(i+1) = iao(i) + temp
        ao(Iao(i):Iao(i+1)-1) = a(Ia(i):diag(i))
        jao(Iao(i):Iao(i+1)-1) = ja(Ia(i):diag(i))
    enddo

    endsubroutine
    !------------------------------------------------------------------------
    subroutine getu (n,a,ja,ia,ao,jao,iao)
    integer ind, n, ja(*), iao(*), jao(*)
    integer temp, ia(*)
    real*8 a(*), ao(*)
    ! this subroutine extracts the upper triangular part of a sparse matrix stored in csr format

    integer, dimension(n) :: diag
    integer i, j

    do i=1,n
        do j=Ia(i),Ia(i+1)-1
            if (i==Ja(j)) then
                diag(i) = j
                exit
            endif
        enddo
    enddo

    iao(1) = 1
    do i=1,n
        temp = Ia(i+1) - diag(i)
        iao(i+1) = iao(i) + temp
        ao(Iao(i):Iao(i+1)-1) = a(diag(i):Ia(i+1)-1)
        jao(Iao(i):Iao(i+1)-1) = ja(diag(i):Ia(i+1)-1)
    enddo

    endsubroutine

    !Preconditioned BicgStab: 1、Jacobi preconditioner 2、SSOR preconditioner
    subroutine BiCGSTAB_pre(K_mat, Ia, Ja, b, x, eps, n, itmax)
    !---------------------------------------------------------------------------------------!
    !	this code is based on the algo given in wikipedia :
    !	http://en.wikipedia.org/wiki/Biconjugate_gradient_stabilized_method
    !---------------------------------------------------------------------------------------!
    integer, intent(in) :: n, Ja(:)
    integer, intent(in) :: Ia(:)
    integer, intent(inout) :: itmax
    real*8, intent(inout) :: K_mat(:), b(n)
    real*8, intent(in) :: eps
    real*8, intent(inout) :: x(n)

    integer*8 i, j
    real*8 rho, rhoold, alpha, beta, omega, babs, error, aii
    real*8, dimension(n) :: r, rhat, p, v, s, t, y, z
    integer, dimension(n) :: diag
    real*8, dimension(itmax) :: err_rec
    integer half,cr,t00,t11,iprint,vrss

    !extract the lower and upper triangular parts of the sparse matrix (K_mat, Ia, Ja) obtained from 19-point compact differene scheme
    integer, dimension(n+1) :: Iaol, Iaou
    integer, dimension((Ia(n+1)-1+n)/2) :: Jaol, Jaou
    real*8, dimension((Ia(n+1)-1+n)/2) :: aol, aou

    err_rec = 0
    do i=1,n
        do j=Ia(i),Ia(i+1)-1
            if (i==Ja(j)) then
                diag(i) = j
                exit
            endif
        enddo
    enddo

    do i=1,n
        aii = K_mat(diag(i))
        K_mat(Ia(i):(Ia(i+1)-1)) = K_mat(Ia(i):(Ia(i+1)-1))/aii
        b(i) = b(i)/aii
    enddo

    !call getl (n,K_mat,Ja,Ia,aol,Jaol,Iaol)
    !call getu (n,K_mat,Ja,Ia,aou,Jaou,Iaou)

    !extract the lower and upper triangular parts of the sparse matrix (K_mat, Ia, Ja)
    !call system_mem_usage(vrss)
    !write(*,*) 'memory inspection in solver:', real(vrss)/1024**2
    !call system_clock(count_rate=cr)
    !call system_clock(t00)


    !print *, "BICGStab iterations begin ..."
    !call amux (n, x, r, K_mat, Ja, Ia)
    call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, x, r)
    !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, x, r)
    r = b - r
    !r = b - matmul(A, x)
    rhat = r
    rho = 1
    alpha = 1
    omega = 1
    v = 0
    p = 0
    babs = norm2(b)
    error = norm2(r)/babs
    do i=1, itmax
        !print *, i, error
        if (error < eps) then
            itmax = i-1
            exit
        endif
        err_rec(i) = error
        rhoold = rho
        rho = dot_product(rhat, r)
        beta = (rho / rhoold) * (alpha / omega)
        p = r + beta * (p - omega * v)
        !Solve My = p
        call Msolve_Jacobi(y,p)
        !v = matmul(A, y)
        !call amux (n, y, v, K_mat, Ja, Ia)
        call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, y, v)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, y, v)
        alpha = rho / dot_product(rhat, v)
        s = r - alpha * v
        !Solve Mz = s
        call Msolve_Jacobi(z,s)
        !t = matmul(A, z)
        !call amux (n, z, t, K_mat, Ja, Ia)
        call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, z, t)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, z, t)
        omega = dot_product(t, s) / dot_product(t, t)
        x = x + alpha * y + omega * z
        r = s - omega * t
        error = norm2(r) / babs
    end do
    !write(*,"('Pre_BicgStab Iterations: ',I5, '     rho =',E13.3)"), i-1, error

    !call system_clock(t11)
    !print *, 'Solving time for BICGSTAB-PRE: ', (t11-t00)/real(cr)

    !open(33,name='3derror_rec.txt')
    !do i= 1,itmax
    !if(err_rec(i)/=0)then
    !    write(33,*)i,err_rec(i)
    !endif
    !enddo
    !close(33)

    contains

    subroutine Msolve_Jacobi(x,y) !Jacobi preconditioner
    real*8::x(:),y(:)

    !M = D   solve Mx = y
    x = y/K_mat(diag)

    end subroutine

    subroutine Msolve_SGS(x,y) !Symmetric Gauss-Seidel preconditioner
    real*8::x(:),y(:)

    real*8, dimension(n):: z

    !M =(D-L)inv(D)(D-U)   solve Mx = y

    !call mkl_dcsrtrsv('U', 'T', 'N', n, K_mat, Ia, Ja, y, z)   对称矩阵
    !z = z*K_mat(Ia(1:n))
    !call mkl_dcsrtrsv('U', 'N', 'N', n, K_mat, Ia, Ja, z, x)

    call mkl_dcsrtrsv('L', 'N', 'N', n, K_mat, int(Ia), Ja, y, z)
    z = z*K_mat(diag)
    call mkl_dcsrtrsv('U', 'N', 'N', n, K_mat, int(Ia), Ja, z, x)

    end subroutine

    subroutine Msolve_SSOR_32(x,y) !Symmetric Successive Over-Relaxation preconditioner
    real*8::x(:),y(:)

    real*8, dimension(n):: z

    !M =(D-\omega L)inv(D)(D- \omega U)   solve Mx = y

    K_mat(diag) = K_mat(diag)*(1.0/ssor_omega_bicg)

    !call mkl_dcsrtrsv('U', 'T', 'N', n, K_mat, Ia, Ja, y*(1.0/omega), z)  对称矩阵
    !z = z*K_mat(Ia(1:n))
    !call mkl_dcsrtrsv('U', 'N', 'N', n, K_mat, Ia, Ja, z, x)    对称矩阵

    call mkl_dcsrtrsv('L', 'N', 'N', n, K_mat, int(Ia), Ja, y*(1.0/ssor_omega_bicg), z)
    z = z*K_mat(diag)
    call mkl_dcsrtrsv('U', 'N', 'N', n, K_mat, int(Ia), Ja, z, x)

    K_mat(diag) = K_mat(diag)*ssor_omega_bicg

    end subroutine

    subroutine Msolve_SSOR(x,y) !Symmetric Successive Over-Relaxation preconditioner
    real*8::x(:),y(:)

    real*8, dimension(n):: z

    !M =(D-\omega L)inv(D)(D- \omega U)   solve Mx = y

    !K_mat(diag) = K_mat(diag)*(1.0/ssor_omega)
    aou(Iaou(1:n)) = aou(Iaou(1:n))*(1.0/ssor_omega_bicg)
    aol(Iaol(2:n+1)-1) = aol(Iaol(2:n+1)-1)*(1.0/ssor_omega_bicg)

    call mkl_dcsrtrsv('L', 'N', 'N', n, aol, Iaol, Jaol, y*(1.0/ssor_omega_bicg), z)
    z = z*aol(Iaol(2:n+1)-1)
    !z = z*K_mat(diag)
    call mkl_dcsrtrsv('U', 'N', 'N', n, aou, Iaou, Jaou, z, x)

    aou(Iaou(1:n)) = aou(Iaou(1:n))*ssor_omega_bicg
    aol(Iaol(2:n+1)-1) = aol(Iaol(2:n+1)-1)*ssor_omega_bicg

    end subroutine

    end subroutine


    subroutine gseidel(K_mat, Ia, Ja, bb, iter, x, ND, tol, Db)
    integer::ND, iter, Ia(:), Ja(:),Db(:)
    real*8::K_mat(:), bb(ND), x(ND)
    real*8::tol

    integer i
    real*8,allocatable::dx(:),r(:)

    allocate(dx(ND),r(ND))

    !r=b-A*x;
    call mkl_dcsrsymv('U', ND, K_mat, Ia, Ja, x, r)
    r = bb - r
    do i=1,iter
        !dx=Q\r; ! Q=tril(A)
        call mkl_dcsrtrsv('U', 'T', 'N', ND, K_mat, Ia, Ja, r, dx)
        x = x + dx
        call mkl_dcsrsymv('U', ND, K_mat, Ia, Ja, x, r)
        r = bb - r
        if (norm2(r)/norm2(bb)<tol) exit
    enddo

    deallocate(dx,r)
    end subroutine


    subroutine pardiso_spd(a,ia,ja,b,nrhs,x,n,nnz)
    integer :: ia(:), ja(:), nrhs
    real*8 :: a(:),b(:),x(:)
    integer::n,nnz

    !.. internal solver memory pointer
    type(mkl_pardiso_handle), allocatable  :: pt(:)
    !.. all other variables
    integer maxfct, mnum, mtype, phase, error, msglvl
    integer error1
    integer, allocatable :: iparm( : )

    integer i, idum(1)
    real*8 ddum(1)
    !.. fill all arrays containing matrix data.
    maxfct = 1
    mnum = 1

    !.. set up pardiso control parameter
    !..
    allocate( iparm ( 64 ) )

    iparm = 0

    iparm(1) = 1 ! no solver default
    iparm(2) = 3 ! fill-in reordering from metis
    iparm(4) = 0 ! no iterative-direct algorithm
    iparm(5) = 0 ! no user fill-in reducing permutation
    iparm(6) = 0 ! solution on the first n compoments of x
    iparm(8) = 9 ! numbers of iterative refinement steps
    iparm(10) = 13 ! perturbe the pivot elements with 1e-13
    iparm(11) = 1 ! use nonsymmetric permutation and scaling mps
    iparm(13) = 0 ! maximum weighted matching algorithm is switched-off (default for symmetric). try iparm(13) = 1 in case of inappropriate accuracy
    iparm(14) = 0 ! output: number of perturbed pivots
    iparm(18) = -1 ! output: number of nonzeros in the factor lu
    iparm(19) = -1 ! output: mflops for lu factorization
    iparm(20) = 0 ! output: numbers of cg iterations

    error  = 0 ! initialize error flag
    msglvl = 0 ! 1 for print statistical information
    !mtype  =  2 ! real and symmetric positive definite
    !mtype  = -2 ! real and symmetric indefinite
    mtype = 11 ! real and nonsymmetric

    !.. initiliaze the internal solver memory pointer. this is only
    ! necessary for the first call of the pardiso solver.

    allocate ( pt ( 64 ) )
    do i = 1, 64
        pt( i )%dummy =  0
    end do

    !.. reordering and symbolic factorization, this step also allocates
    ! all memory that is necessary for the factorization

    phase = 11 ! only reordering and symbolic factorization

    call pardiso (pt, maxfct, mnum, mtype, phase, n, a, ia, ja, &
        idum, nrhs, iparm, msglvl, ddum, ddum, error)

    !write(*,*) 'reordering completed ... '
    if (error /= 0) then
        write(*,*) 'the following error was detected: ', error
        goto 1000
    end if
    !write(*,*) 'number of nonzeros in factors = ',iparm(18)
    !write(*,*) 'number of factorization mflops = ',iparm(19)

    !.. factorization.
    phase = 22 ! only factorization
    call pardiso (pt, maxfct, mnum, mtype, phase, n, a, ia, ja, &
        idum, nrhs, iparm, msglvl, ddum, ddum, error)
    write(*,*) 'factorization completed ... '
    if (error /= 0) then
        write(*,*) 'the following error was detected: ', error
        goto 1000
    endif

    !.. back substitution and iterative refinement
    iparm(8) = 2 ! max numbers of iterative refinement steps
    phase = 33 ! only factorization
    do i=1, 1
        call pardiso (pt, maxfct, mnum, mtype, phase, n, a, ia, ja, &
            idum, 1, iparm, msglvl, b, x, error)
        write(*,*) 'solve completed ... '
        if (error /= 0) then
            write(*,*) 'the following error was detected: ', error
            goto 1000
        endif
    enddo

1000 continue
    !.. termination and release of memory
    phase = -1 ! release internal memory
    call pardiso (pt, maxfct, mnum, mtype, phase, n, ddum, idum, idum, &
        idum, nrhs, iparm, msglvl, ddum, ddum, error1)

    if ( allocated( iparm ) )   deallocate( iparm )

    if (error1 /= 0) then
        write(*,*) 'the following error on release stage was detected: ', error1
    endif

    endsubroutine


    !Jacobi CG法求解Ax=b
    subroutine jcg_csr(K_mat, Ia, Ja, bb, iter, x0, ND, tol,Db)
    integer::ND, iter, Ia(:), Ja(:),Db(:)
    real*8::K_mat(:), bb(ND), x0(ND)
    real*8::tol

    integer i
    real*8 rho0,rho1,alpha
    real*8,allocatable::p0(:),r0(:),q(:),M(:),z0(:)

    allocate(p0(ND),r0(ND),M(ND),q(ND),z0(ND))

    M = K_mat(Ia(1:ND))

    call mkl_dcsrsymv('U', ND, K_mat, Ia, Ja, x0, r0)
    r0 = bb - r0
    z0=r0/M
    p0=z0
    rho0=dot_product(r0,z0)
    do i=1,iter
        if (norm2(r0)/norm2(bb)<tol) exit
        call mkl_dcsrsymv('U', ND, K_mat, Ia, Ja, p0, q)
        alpha=rho0/dot_product(p0,q)
        x0=x0+alpha*p0
        r0=r0-alpha*q
        z0=r0/M
        rho1=dot_product(r0,z0)
        p0=z0+rho1/rho0*p0
        rho0=rho1
    enddo
    write(*,"(' Iterations: ',I3, '     rho =',E13.3)"), i-1, norm2(r0)/norm2(bb)

    deallocate(p0,r0,q,M,z0)

    end subroutine

    subroutine BiCGSTAB(K_mat, Ia, Ja, b, x, eps, n, itmax)
    !---------------------------------------------------------------------------------------!
    !	this code is based on the algo given in wikipedia :
    !	http://en.wikipedia.org/wiki/Biconjugate_gradient_stabilized_method
    !---------------------------------------------------------------------------------------!
    integer, intent(in) :: n, Ia(n+1), Ja(:)
    integer, intent(inout) :: itmax
    real*8, intent(in) :: K_mat(:), b(n)
    real*8, intent(in) :: eps
    real*8, intent(inout) :: x(n)

    integer i
    real*8, dimension(n) :: r, rhat, p, v, s, t
    real*8 rho, rhoold, alpha, beta, omega
    real*8 babs, error
    integer half,cr,t00,t11,iprint

    call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, x, r)
    !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, x, r)
    r = b - r
    !r = b - matmul(A, x)
    rhat = r
    rho = 1
    alpha = 1
    omega = 1
    v = 0
    p = 0
    babs = norm2(b)
    error = norm2(r)/babs

    do i=1, itmax
        if (error < eps) then
            itmax = i-1
            exit
        endif
        rhoold = rho
        rho = dot_product(rhat, r)
        beta = (rho / rhoold) * (alpha / omega)
        p = r + beta * (p - omega * v)
        !v = matmul(A, p)
        call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, p, v)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, p, v)
        alpha = rho / dot_product(rhat, v)
        s = r - alpha * v
        !t = matmul(A, s)
        call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, s, t)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, s, t)
        omega = dot_product(t, s) / dot_product(t, t)
        x = x + alpha * p + omega * s
        r = s - omega * t
        error = norm2(r) / babs
    end do
    !write(*,"(' Iterations: ',I3, '     Relative resudual =', E13.3)"), itmax, error

    end subroutine

    subroutine BiCGSTAB_mv(Ax, b, x, eps, n, itmax)
    !---------------------------------------------------------------------------------------!
    !	this code is based on the algo given in wikipedia :
    !	http://en.wikipedia.org/wiki/Biconjugate_gradient_stabilized_method
    !---------------------------------------------------------------------------------------!
    integer, intent(in) :: n
    integer, intent(inout) :: itmax
    real*8, intent(in) :: b(n)
    real*8, intent(in) :: eps
    real*8, intent(inout) :: x(n)

    interface
    subroutine Ax(y, x, n)
    integer, intent(in) :: n
    real*8, intent(in) :: x(:)
    real*8, intent(out) :: y(:)
    end subroutine Ax
    end interface

    integer i
    real*8, dimension(n) :: r, rhat, p, v, s, t
    real*8 rho, rhoold, alpha, beta, omega
    real*8 babs, error
    integer half,cr,t00,t11,iprint

    !call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, x, r)
    !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, x, r)
    call Ax(r, x, n)
    r = b - r
    !r = b - matmul(A, x)
    rhat = r
    rho = 1
    alpha = 1
    omega = 1
    v = 0
    p = 0
    babs = norm2(b)
    error = norm2(r)/babs

    do i=1, itmax
        if (error < eps) then
            itmax = i-1
            exit
        endif
        rhoold = rho
        rho = dot_product(rhat, r)
        beta = (rho / rhoold) * (alpha / omega)
        p = r + beta * (p - omega * v)
        !v = matmul(A, p)
        !call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, p, v)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, p, v)
        call Ax(v, p, n)
        alpha = rho / dot_product(rhat, v)
        s = r - alpha * v
        !t = matmul(A, s)
        !call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, s, t)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, s, t)
        call Ax(t, s, n)
        omega = dot_product(t, s) / dot_product(t, t)
        x = x + alpha * p + omega * s
        r = s - omega * t
        error = norm2(r) / babs
    end do
    !write(*,"(' Iterations: ',I3, '     Relative resudual =', E13.3)"), itmax, error

    end subroutine
    
    subroutine BiCGSTAB_param(Ax, b, x, eps, n, itmax, dt_sub)
    !---------------------------------------------------------------------------------------!
    !	this code is based on the algo given in wikipedia :
    !	http://en.wikipedia.org/wiki/Biconjugate_gradient_stabilized_method
    !---------------------------------------------------------------------------------------!
    integer, intent(in) :: n
    integer, intent(inout) :: itmax
    real*8, intent(in) :: b(n)
    real*8, intent(in) :: eps, dt_sub
    real*8, intent(inout) :: x(n)

    interface
    subroutine Ax(y, x, param)
    real*8, intent(in) :: param
    real*8, intent(in) :: x(:)
    real*8, intent(out) :: y(:)
    end subroutine Ax
    end interface

    integer i
    real*8, dimension(n) :: r, rhat, p, v, s, t
    real*8 rho, rhoold, alpha, beta, omega
    real*8 babs, error
    integer half,cr,t00,t11,iprint

    !call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, x, r)
    !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, x, r)
    call Ax(r, x, dt_sub)
    r = b - r
    !r = b - matmul(A, x)
    rhat = r
    rho = 1
    alpha = 1
    omega = 1
    v = 0
    p = 0
    babs = norm2(b)
    error = norm2(r)/babs

    do i=1, itmax
        if (error < eps) then
            itmax = i-1
            exit
        endif
        rhoold = rho
        rho = dot_product(rhat, r)
        beta = (rho / rhoold) * (alpha / omega)
        p = r + beta * (p - omega * v)
        !v = matmul(A, p)
        !call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, p, v)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, p, v)
        call Ax(v, p, dt_sub)
        alpha = rho / dot_product(rhat, v)
        s = r - alpha * v
        !t = matmul(A, s)
        !call mkl_dcsrgemv('N', n, K_mat, Ia, Ja, s, t)
        !call mkl_dcsrsymv('U', n, K_mat, Ia, Ja, s, t)
        call Ax(t, s, dt_sub)
        omega = dot_product(t, s) / dot_product(t, t)
        x = x + alpha * p + omega * s
        r = s - omega * t
        error = norm2(r) / babs
    end do
    !write(*,"(' Iterations: ',I3, '     Relative resudual =', E13.3)"), itmax, error

    end subroutine

    subroutine gmres(Ax, b, x, n, m, max_restart, tol, info)
    implicit none
    integer, intent(in) :: n, max_restart
    integer, intent(inout) :: m
    real*8, intent(in) :: b(n), tol
    real*8, intent(inout) :: x(n)
    integer, intent(out) :: info

    interface
    subroutine Ax(y, x, n)
    integer, intent(in) :: n
    real*8, intent(in) :: x(:)
    real*8, intent(out) :: y(:)
    end subroutine
    end interface

    ! 局部变量
    integer :: i, j, k, restart
    real*8 :: r(n), v(n, m+1), h(m+1, m), c(m), s(m), g(m+1), y(m)
    real*8 :: beta, r_norm, av_norm, eps, dot_product_temp

    ! 初始化
    info = 0
    eps = epsilon(1.0d0)  ! 机器精度
    g = 0.0d0
    restart_loop: do restart = 1, max_restart

        ! 计算初始残差: r = b - A*x
        call Ax(r, x, n)
        r = b - r
        beta = norm2(r)

        ! 检查收敛
        if (beta < tol) then
            info = 0
            return
        end if

        ! Arnoldi过程初始化
        v(:,1) = r / beta
        g(1) = beta
        h = 0.0d0

        ! Arnoldi过程 (构建Krylov子空间)
        do j = 1, m
            ! 计算矩阵向量乘积: v_{j+1} = A*v_j
            call Ax(v(:,j+1), v(:,j), n)

            ! 修正Gram-Schmidt正交化
            do i = 1, j
                dot_product_temp = dot_product(v(:,i), v(:,j+1))
                h(i,j) = dot_product_temp
                v(:,j+1) = v(:,j+1) - dot_product_temp * v(:,i)
            end do

            h(j+1,j) = norm2(v(:,j+1))

            ! 线性相关性检查
            if (h(j+1,j) < eps * beta) then
                m = j  ! 调整有效子空间大小
                exit
            end if

            v(:,j+1) = v(:,j+1) / h(j+1,j)

            ! 应用Givens旋转到新列
            do i = 1, j-1
                dot_product_temp = c(i)*h(i,j) + s(i)*h(i+1,j)
                h(i+1,j) = -s(i)*h(i,j) + c(i)*h(i+1,j)
                h(i,j) = dot_product_temp
            end do

            ! 计算新的Givens旋转
            av_norm = sqrt(h(j,j)**2 + h(j+1,j)**2)
            c(j) = h(j,j) / av_norm
            s(j) = h(j+1,j) / av_norm

            ! 应用旋转到Hessenberg矩阵
            h(j,j) = av_norm
            h(j+1,j) = 0.0d0

            ! 应用旋转到g向量
            g(j+1) = -s(j)*g(j)
            g(j) = c(j)*g(j)

            ! 检查收敛
            r_norm = abs(g(j+1))
            if (r_norm < tol) then
                exit
            end if
        end do

        ! 回代求解最小二乘问题: H(1:j,1:j)*y = g(1:j)
        k = min(j, m)
        do i = k, 1, -1
            y(i) = g(i)
            do j = i+1, k
                y(i) = y(i) - h(i,j)*y(j)
            end do
            y(i) = y(i) / h(i,i)
        end do

        ! 更新解: x = x + V(:,1:k)*y
        do i = 1, k
            x = x + y(i)*v(:,i)
        end do

        !print *, r_norm
        ! 检查收敛
        if (r_norm < tol) then
            !    print *, "Gmres iterations: ", restart
            info = 0
            return
        end if
    end do restart_loop

    ! 达到最大重启次数未收敛
    info = 1
    end subroutine gmres


    !Preconditioned CG: 1、Jacobi preconditioner 2、SSOR preconditioner
    subroutine CG_pre(K_mat, Ia, Ja, bb, iter, x0, ND, tol)
    integer::ND, iter, Ia(:), Ja(:)
    real*8::K_mat(:), bb(ND), x0(ND)
    real*8::tol

    integer i
    real*8 rho0,rho1,alpha,normbb
    real*8,allocatable::p0(:),r0(:),q(:),z0(:)

    allocate(p0(ND),r0(ND),q(ND),z0(ND))

    normbb = norm2(bb)

    call mkl_dcsrsymv('U', ND, K_mat, Ia, Ja, x0, r0)
    r0 = bb - r0
    call Msolve_SSOR(z0, r0)

    p0=z0
    rho0=dot_product(r0,z0)
    do i=1,iter
        if (norm2(r0)/normbb<tol) exit
        call mkl_dcsrsymv('U', ND, K_mat, Ia, Ja, p0, q)
        alpha=rho0/dot_product(p0,q)
        x0=x0+alpha*p0
        r0=r0-alpha*q
        call Msolve_SSOR(z0, r0)
        rho1=dot_product(r0,z0)
        p0=z0+rho1/rho0*p0
        rho0=rho1
    enddo
    write(*,"('      Pre_CG Iterations: ',I5, '     rho =',E13.3)"), i-1, norm2(r0)/normbb
    !  iter = i-1

    deallocate(p0,r0,q,z0)

    contains

    subroutine Msolve_J(x,y) !Jacobi preconditioner
    real*8::x(:),y(:)

    x = y/K_mat(Ia(1:ND))

    end subroutine

    subroutine Msolve_GS(x,y) !Symmetric Gauss-Seidel preconditioner
    real*8::x(:),y(:)

    real*8 z(ND)

    !M =(D-L)inv(D)(D-U)
    call mkl_dcsrtrsv('U', 'T', 'N', ND, K_mat, Ia, Ja, y, z)
    z = z*K_mat(Ia(1:ND))
    call mkl_dcsrtrsv('U', 'N', 'N', ND, K_mat, Ia, Ja, z, x)

    end subroutine

    subroutine Msolve_SSOR(x,y) !Symmetric Gauss-Seidel preconditioner
    real*8::x(:),y(:)

    real*8, allocatable:: z(:)

    allocate(z(ND))

    !M =(D-\omega L)inv(D)(D- \omega U)
    K_mat(Ia(1:ND)) = K_mat(Ia(1:ND))*(1.0/ssor_omega_cg)

    call mkl_dcsrtrsv('U', 'T', 'N', ND, K_mat, Ia, Ja, y*(1.0/ssor_omega_cg), z)
    z = z*K_mat(Ia(1:ND))
    call mkl_dcsrtrsv('U', 'N', 'N', ND, K_mat, Ia, Ja, z, x)

    K_mat(Ia(1:ND)) = K_mat(Ia(1:ND))*ssor_omega_cg

    deallocate(z)

    end subroutine

    end subroutine


    end module lin_solver
