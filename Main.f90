    Program TEM_3D_CN_FDTD_Homogeneous
    !用CN_FDTD方法进行三维瞬变电磁正演

    use TEM_FDTD_CN
	use Exam

    implicit none

    integer :: count_rate, count_start, count_end
    real    :: elapsed_time

    !【1】从文件中读取模型空间网格剖分，模型电导率参数
    call Sub_ReadData

    !【2】求网格点x y z方向坐标以及x y z三个方向网格中点到中点的步长
    call Sub_NonUniformGrid

    !【3】时间步迭代求解
    I_s = 1.0d0
    call system_clock(count_rate=count_rate)
    call system_clock(count=count_start)
    call Sub_Iteration
    call system_clock(count=count_end)
    elapsed_time = real(count_end - count_start) / real(count_rate)

    !记录运行时间
    open(11,file = 'Data/Run_time_CN_Adapt.txt',status='old',action='write', position='append')
    write(11,*) 'Computation finished. Run-time is ',elapsed_time,'s.'
    close(11)

    end