Module Exam
	use Mod_Parameters
	use TEM_FDTD_CN
	
	implicit none
	
	contains
	
	Subroutine Sub_ReadData
!读取.dat文件中的数据-----------------------------------------------------------------------------

    integer::i             !临时循环变量
    integer::n_submodel    !电导率分块的块数
    real*8::submodel(1:7) !临时数组

    muz = 1.256637061435917d-6

    inputfile = 'Ex1_Homogeneous_half_space.dat'
    open(12,file = inputfile,status='old')
    read(12,*) SourceGridNum
    read(12,*) n_subloop
    read(12,*) GridSize_min
    read(12,*) NX,NY,NZ
    read(12,*) XS,YS,ZS
    read(12,*) Alpha
    read(12,*) time_total
    read(12,*) n_max
    read(12,*) n_submodel

    n_EX = NX*(NY-1)*(NZ-1)
    n_ey = (NX-1)*NY*(NZ-1)
    n_ez = (NX-1)*(NY-1)*NZ
    ndof = n_EX+n_ey+n_ez
    !非0元数目
    nnz = NX*(2*(4*NY-6)+(5*NY-7)*(NZ-3))+8*((NY-1)*(NZ-1)*(NX-1)) &
        &             +NY*(2*(4*NZ-6)+(5*NZ-7)*(NX-3))+8*((NY-1)*(NZ-1)*(NX-1)) &
        &			+NZ*(2*(4*NX-6)+(5*NX-7)*(NY-3))+8*((NY-1)*(NZ-1)*(NX-1))

    Call Sub_AllocateParameters

    do i = 1,n_submodel    ! Read ranges and conductivities of subareas (S/m).
        read(12,*) submodel(1:7)
        sig(submodel(1):submodel(2),submodel(3):submodel(4),  &
            submodel(5):submodel(6)) = submodel(7)
    end do

    read(12,*) sig_min

    close(12)

    print *, 'Step1. Successfully Read Data...'
	EndSubroutine Sub_ReadData
	
	Subroutine Sub_NonUniformGrid
!非均匀网格，给出网格点坐标、网格步长、网格中点步长--------------------------------

    integer::a             !临时变量
    integer::i             !临时循环变量

    a = (SourceGridNum-1)/2

    do i = XS-a,XS+a
        dx(i) = GridSize_min
    enddo
    do i = XS-a-1,1,-1
        dx(i) = dx(i+1)*2
    enddo
    do i = XS+a+1,NX,1
        dx(i) = dx(i-1)*2
    enddo
    coordinate_x(XS) = -GridSize_min/2.0d0
    do i = XS-1,1,-1
        coordinate_x(i) = coordinate_x(i+1)-dx(i)
    enddo
    do i = XS+1,NX+1,1
        coordinate_x(i) = coordinate_x(i-1)+dx(i-1)
    enddo



    do i = YS-a,YS+a
        dy(i) = GridSize_min
    enddo
    do i = YS-a-1,1,-1
        dy(i) = dy(i+1)*2
    enddo
    do i = YS+a+1,NY,1
        dy(i) = dy(i-1)*2
    enddo
    coordinate_y(YS) = -GridSize_min/2.0d0
    do i = YS-1,1,-1
        coordinate_y(i) = coordinate_y(i+1)-dy(i)
    enddo
    do i = YS+1,NY+1,1
        coordinate_y(i) = coordinate_y(i-1)+dy(i-1)
    enddo


    do i = ZS-a+1,ZS+a
        dz(i) = GridSize_min
    enddo
    do i = ZS-a,1,-1
        dz(i) = dz(i+1)*2
    enddo
    do i = ZS+a+1,NZ,1
        dz(i) = dz(i-1)*2
    enddo
    coordinate_z(ZS+1) = 0.0d0
    do i = ZS,1,-1
        coordinate_z(i) = coordinate_z(i+1)-dz(i)
    enddo
    do i = ZS+2,NZ+1,1
        coordinate_z(i) = coordinate_z(i-1)+dz(i-1)
    enddo

    dx_c = (dx(1:NX-1)+dx(2:NX))/2.0d0
    dy_c = (dy(1:NY-1)+dy(2:NY))/2.0d0
    dz_c = (dz(1:NZ-1)+dz(2:NZ))/2.0d0


    open(13,file='Data/NonUniformGrid.txt',status='replace',action='write')
    write(unit=13, fmt='(*(F16.4))') (dx(i), i=1,NX)
    write(unit=13, fmt='(/)')      ! 写入换行符（虽然Fortran的WRITE语句通常会自动在新行开始，但明确写出也无妨）

    write(unit=13, fmt='(*(F16.4))') (dy(i), i=1,NY)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (dz(i), i=1,NZ)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (dx_c(i),i=1,NX-1)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (dy_c(i),i=1,NY-1)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (dz_c(i),i=1,NZ-1)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (coordinate_x(i),i=1,NX+1)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (coordinate_y(i),i=1,NY+1)
    write(unit=13, fmt='(/)')

    write(unit=13, fmt='(*(F16.4))') (coordinate_z(i),i=1,NZ+1)
    write(unit=13, fmt='(/)')
    close(13)


    print *, 'Step2. Data written to NonUniformGrid.txt ...'


	EndSubroutine Sub_NonUniformGrid
	
	endmodule Exam