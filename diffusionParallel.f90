! Solve the equation dudt = d2udx2 -> dudt - d2udx2 = 0
program diffusionParallel
    use mpi
    implicit none
    integer, parameter :: dp = kind(1.0d0)
    real(dp), allocatable :: u(:), u0(:), ufinal(:)
    real(dp) :: delX, delT, x, t, localMaxVel, globalMaxVel, nu, sigma
    integer :: i, j, nx, nt, ierr, rank, nprocs, nx_local, istart, iend, ilength, right, left, status(MPI_STATUS_SIZE), t2
    character(len=:), allocatable :: row

    ! Start the parallel
    call MPI_INIT(ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, nprocs, ierr)

    ! Basic assignments
    x = 1.0_dp
    t = 0.01_dp
    delX = 0.05_dp
    nu = 1.0_dp
    nx = nint(x/delX)
    sigma = 0.10_dp

    ! Assign right left for the exchange
    left = rank - 1
    right = rank + 1

    ! Tempoary periodic
    if (rank == 0) then
        left = nprocs - 1  ! Wrap around to last process
    end if
    if (rank == nprocs - 1) then
        right = 0  ! Wrap around to first process
    end if

    ! Deal with space in multiprocessing -> Assigning the regions for each rank -> Decomposition
    ilength = (nx/nprocs) ! Assuming even division
    istart = ilength * rank ! Where should each rank start from
    iend = (ilength + 1) * rank ! Where will each rank end
    
    ! Allocate the velocity integers:
    allocate(u(0:ilength + 1), u0(0:ilength + 1), ufinal(nx)) ! 0 and ilength + 1 are the ghost cells

    ! Initialise U -> I also need a global here similar to the time thing
    do i = 0, ilength
        u(i) = 2*exp(-((nx/2) - (i + ilength*rank))**2/(sigma)) ! The initialisation hasnt happened on the ghost cells
    end do
    u0 = U

    ! For postProcessing
    allocate(character(len=nx) :: row)
    row = repeat(' ', nx)

    ! Use the CFL condition to find delT
    localMaxVel = maxval(u)
    call MPI_Allreduce(localMaxVel, globalMaxVel, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD, ierr)
    delT = delX**2/(3*nu)
    nt = nint(t/delT)

    do i = 0, nt
        ! Do exchange
        call MPI_SENDRECV(u0(1), 1, MPI_DOUBLE, left, 0, u0(ilength + 1), 1, MPI_DOUBLE, right, 0, MPI_COMM_WORLD, status, ierr) ! Sending and Recieving the data from the right
        call MPI_SENDRECV(u0(ilength), 1, MPI_DOUBLE, right, 0, u0(0), 1, MPI_DOUBLE, left, 0, MPI_COMM_WORLD, status, ierr) ! Sending and Recieving the data from the left -> Ghost cells are full

        ! Run Simulation
        do j = 1, ilength
            u(j) = u0(j) + d2udx2(u0(j - 1), u0(j), u0(j + 1), delX) * delT
        end do

        ! Refresh
        u0 = u
        
        ! Applying the actual no-slip on the actual boundaries
        if (rank == 0) then
            u0(1) = 0
        else if (rank == nprocs - 1) then
            u0(ilength) = 0
        end if
        ! Printing to help visualise while its running -> Need the entire 
        call MPI_GATHER(u(1:ilength), ilength, MPI_DOUBLE, ufinal, ilength, MPI_DOUBLE, 0, MPI_COMM_WORLD, ierr)
        do t2 = 1, nx
            if (ufinal(t2) < 0.2) then
                row(t2:t2) = ' '
            else if (ufinal(t2) < 0.4) then
                row(t2:t2) = 'o'
            else if (ufinal(t2) < 0.6) then
                row(t2:t2) = '0'
            else
                row(t2:t2) = '*'
            end if
        end do
        if (rank == 0) then
            print '(A F8.4 A A)', 'Time: ', i*delT, '|', row  
        end if
    end do
    
    ! print*,'Ran Without Errors'

    call MPI_Finalize(ierr)
    contains
    function d2udx2(u0, u, u1, delX) result(val)
        implicit none
        real(dp), intent(in) :: u0, u, delX, u1
        real(dp) :: val

        val = nu * (u0 - 2.0_dp* u + u1)/delX**2
    end function d2udx2
end program diffusionParallel