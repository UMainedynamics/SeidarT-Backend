program main 
    ! ==========================================================================
    ! 
    !
    ! Refer to the Makefile in the root directory for compile directions and 
    ! options. To run use the command:
    ! 
    !       seidartfdtd <input.json> [seismic=<true|false>]
    ! ==========================================================================
    
    ! Types are defined in seidartio
    use seidartio 
    use cpmlfdtd 
    use seidart_types 
    use imex, only: biot_poroviscoelasticity3
                    ! biot_poroviscoelasticity25, &
                    ! biot_poroviscoelasticity2
    
    use pseudospectralfdtd, only:   seismic2_pseudospectral_rk4, &
                                    seismic25_pseudospectral_rk4, &
                                    seismic3_pseudospectral_rk4
    
    implicit none 
    
    type(Domain_Type) :: domain 
    type(Source_Type) :: seismic_source
    type(Source_Type) :: electromagnetic_source
    
    ! integer, allocatable :: geometry(:,:) 
    character(len=256) :: arg
    character(len=256) :: input_json_file 
    logical :: seismic
    logical :: biot
    integer :: argc, i
    character(len=256) :: key, value, density_method
    
    ! ---------------------------- Parse CLI -----------------------------------
    ! Get the number of command line arguments
    argc = command_argument_count() 

     ! Check if the right number of arguments are provided
    if (argc < 1) then
        print *, 'Usage: main <input.json> [seismic=<true|false>] [biot=<true|false>] [density_method=<arithmetic|geometric|harmonic>]'
        stop
    end if
     
    ! Get the first command-line argument (input.json)
    call get_command_argument(1, input_json_file)
    call parse_json(trim(input_json_file), domain, seismic_source, electromagnetic_source)

    ! Set defaults
    ! seismic flag 
    seismic = .true.
    biot = .false.
    density_method = 'arithmetic'
    
    ! loop over any further key=value flags
    do i = 2, argc
        call get_command_argument(i, arg)
        if (index(arg,'=') > 0) then
        key = adjustl(  trim(arg(1:index(arg,'=')-1))  )
        value = adjustl(  trim(arg(index(arg,'=')+1:))    )
        select case (key)
        case ('seismic')
            if (value == 'true') then
                seismic = .true.
                biot = .false.
            else if (value == 'false') then
                seismic = .false.
            end if
        case ('biot') ! Biot is only for elastic, but we will set seismic to false here
            if (value == 'true') then
                biot = .true.
                seismic = .false.
            else if (value == 'false') then
                biot = .false.
            end if
        case ('density_method')
            density_method = adjustl(value)
        case default
            ! ignore other flags
        end select
        end if
    end do

    domain%nx = domain%nx + 2*domain%npml
    domain%ny = domain%ny + 2*domain%npml
    domain%nz = domain%nz + 2*domain%npml

    ! Validate density_method
    select case (trim(density_method))
    case ('harmonic','geometric','arithmetic','none')
        ! OK
    case default
        print *, 'Error: invalid density_method "', density_method, '".'
        print *, '       Must be one of: harmonic, geometric, arithmetic, none'
        error stop
    end select
    
    
    !----------------------------------------------------------------------
    ! dispatch to the correct solver
    if (domain%dim == 3.0) then

        if (seismic) then
            print *, "Running 3D seismic model with", seismic_source%time_steps, "time steps"
            if (domain%numerical_model == 'sgfdtd') then
                call seismic3(domain, seismic_source, density_method, .TRUE.)
            else
                call seismic3_pseudospectral_rk4(domain, seismic_source, SINGLE_OUTPUT=.true.)
            end if
        else if (biot) then
            print *, "Running 3D poroviscoelastic model with", seismic_source%time_steps, "time steps"
            call biot_poroviscoelasticity3(domain, seismic_source, 'ARS222')
        else
            print *, "Running 3D electromagnetic model with", electromagnetic_source%time_steps, "time steps"
            call electromag3(domain, electromagnetic_source, .TRUE.)
        end if

    else if (domain%dim == 2.5) then

        if (seismic) then
            print *, "Running 2.5D seismic model with", seismic_source%time_steps, "time steps"
            if (domain%numerical_model == 'sgfdtd') then
                call seismic25(domain, seismic_source)
            else
                call seismic25_pseudospectral_rk4(domain, seismic_source)
            end if
        else if (biot) then
            print *, "Running 2.5D poroviscoelastic model with", seismic_source%time_steps, "time steps"
            error stop '2.5D Biot solver is not implemented.'
            ! call biot_poroviscoelasticity25(domain, seismic_source)
        else
            print *, "Running 2.5D electromagnetic model with", electromagnetic_source%time_steps, "time steps"
            call electromag25(domain, electromagnetic_source)
        end if
    else    ! dim == 2.0

        if (seismic) then
            print *, "Running 2D seismic model with", seismic_source%time_steps, "time steps"
            if (domain%numerical_model == 'sgfdtd') then
                call seismic2(domain, seismic_source, density_method, .TRUE.)
            else
                call seismic2_pseudospectral_rk4(domain, seismic_source, SINGLE_OUTPUT=.true.)
            end if
        else if (biot) then
            print *, "Running 2D poroviscoelastic model with", seismic_source%time_steps, "time steps"
            error stop '2D Biot solver is not implemented.'
            ! call biot_poroviscoelasticity2(domain, seismic_source, density_method, .TRUE.)
        else
            print *, "Running 2D electromagnetic model with", electromagnetic_source%time_steps, "time steps"
            call electromag2(domain, electromagnetic_source, .TRUE.)
        end if

  end if

    
    ! --------------------------------------------------------------------------
end program main 
