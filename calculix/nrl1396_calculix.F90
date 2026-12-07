!=====================================================================
! nrl1396_calculix.F90
!
! Reads CalculiX modal analysis results:
!   <job>.dat : eigenfrequencies, modal participation factors, and
!               effective modal mass (X, Y, Z)
!   <job>.frd : mesh nodes (2C), elements (3C), and modal DISP,
!               STRESS, and FORC fields
!
! Configured via input.nml (or CLI argument) with &files, &nrl_params,
! and &spectrum_params.
!
! Outputs:
!   - <job>_nrl.frd      (CalculiX post-processing format)
!   - <job>_nrl.vtu      (ParaView XML UnstructuredGrid)
!   - shock_spectrum.csv (Modal design spectrum summary)
!   - <job>_nrl.dat      (Optional printed text tables)
!=====================================================================
program nrl1396_calculix

   use iso_fortran_env, only: real64
   implicit none

   integer, parameter :: dp = real64
   integer, parameter :: maxmode = 1000

   ! --- Namelist: &files ---
   character(len=256) :: nml_file, err_msg
   character(len=256) :: job_name, dat_file, frd_file
   character(len=256) :: out_frd_file, out_vtu_file, out_dat_file, csv_file
   logical :: write_frd, write_vtu
   logical :: print_summary, print_eigenvectors, print_nrl_dat

   ! --- Namelist: &nrl_params ---
   integer  :: axes(3)
   real(dp) :: g, min_shock_g
   logical  :: apply_min_g
   real(dp) :: ACCA, ACCB, ACCC, ACCD, ACC1, ACC2, ACC3
   real(dp) :: VELA, VELB, VELC, VEL1, VEL2, VEL3

   ! --- Namelist: &spectrum_params ---
   logical :: use_custom_spectrum
   character(len=256) :: spectrum_file
   integer :: shock_dir
   character(len=32)  :: interp_type, comb_method
   real(dp) :: spectrum_scale

   namelist /files/ job_name, dat_file, frd_file, out_frd_file, out_vtu_file, &
                    out_dat_file, csv_file, write_frd, write_vtu, &
                    print_summary, print_eigenvectors, print_nrl_dat

   namelist /nrl_params/ axes, g, apply_min_g, min_shock_g, &
                         ACCA, ACCB, ACCC, ACCD, ACC1, ACC2, ACC3, &
                         VELA, VELB, VELC, VEL1, VEL2, VEL3

   namelist /spectrum_params/ use_custom_spectrum, spectrum_file, shock_dir, &
                              interp_type, comb_method, spectrum_scale

   ! --- Modal & Spectrum Variables ---
   integer :: nmode, nsets, i, j, d, iq, r, c, m, k, nl, nn, nelem, ihead, ios, mode, icount
   integer :: u_nml, u_out, idx_map
   character(len=12) :: direction(3), set_labels(4)
   character(len=8)  :: qname, qnames(3)

   real(dp) :: omega(maxmode), freq(maxmode)
   real(dp) :: gam(3,maxmode), eff(3,maxmode), scl(3,maxmode)
   real(dp) :: af_dir(3), vf_dir(3)
   real(dp) :: weight, ao, vo, aa, va, dacc, dvel, da, spec_val
   real(dp) :: rmax, ssum, asum, x

   ! --- Custom Spectrum Table ---
   integer :: nspec
   real(dp), allocatable :: spec_freq(:), spec_acc(:)

   ! --- FRD Mesh & Field Storage ---
   character(len=132), allocatable :: lines(:)
   real(dp), allocatable :: coords(:,:)       ! (3, nn)
   integer,  allocatable :: nodeid(:)         ! (nn)
   integer,  allocatable :: elemid(:), etype(:), enodes(:,:)
   real(dp), allocatable :: val(:,:,:,:)      ! (comp, node, mode, quantity)
   real(dp), allocatable :: res(:,:,:,:)      ! (comp, node, set 1..4, quantity)
   integer :: nfound(3), max_nid
   integer, allocatable :: nid_to_idx(:)

   direction = [character(len=12) :: 'FORE_AFT', 'VERTICAL', 'ATHWART']
   qnames    = [character(len=8)  :: 'DISP', 'STRESS', 'FORC']

   !---------------------------------------------------------
   ! 0. Set defaults & read input namelist file
   !---------------------------------------------------------
   job_name           = 'job'
   dat_file           = ''
   frd_file           = ''
   out_frd_file       = ''
   out_vtu_file       = ''
   out_dat_file       = ''
   csv_file           = 'shock_spectrum.csv'
   write_frd          = .true.
   write_vtu          = .true.
   print_summary      = .true.
   print_eigenvectors = .false.
   print_nrl_dat      = .false.

   axes        = [1, 2, 3]
   g           = 386.0_dp
   apply_min_g = .true.
   min_shock_g = 6.0_dp
   ACCA = 10.4_dp; ACCB = 480.0_dp; ACCC = 20.0_dp; ACCD = 0.0_dp
   ACC1 = 0.4_dp;  ACC2 = 1.0_dp;   ACC3 = 1.0_dp
   VELA = 20.0_dp; VELB = 480.0_dp; VELC = 100.0_dp
   VEL1 = 0.4_dp;  VEL2 = 1.0_dp;   VEL3 = 1.0_dp

   use_custom_spectrum = .false.
   spectrum_file       = 'custom_spectrum.txt'
   shock_dir           = 2
   interp_type         = 'loglog'
   comb_method         = 'NRL'
   spectrum_scale      = 386.0_dp

   if (command_argument_count() >= 1) then
      call get_command_argument(1, nml_file)
   else
      nml_file = 'input.nml'
   endif

   open(newunit=u_nml, file=trim(nml_file), status='old', action='read', iostat=ios, iomsg=err_msg)
   if (ios /= 0) then
      print *, 'ERROR: Cannot open ', trim(nml_file)
      print *, 'Details: ', trim(err_msg)
      stop 1
   endif

   read(u_nml, nml=files, iostat=ios, iomsg=err_msg)
   if (ios /= 0) then
      print *, 'ERROR: Failed reading &files from ', trim(nml_file)
      print *, 'Details: ', trim(err_msg)
      stop 1
   endif

   rewind(u_nml)
   read(u_nml, nml=nrl_params, iostat=ios, iomsg=err_msg)
   if (ios /= 0) then
      print *, 'ERROR: Failed reading &nrl_params from ', trim(nml_file)
      print *, 'Details: ', trim(err_msg)
      stop 1
   endif

   rewind(u_nml)
   read(u_nml, nml=spectrum_params, iostat=ios, iomsg=err_msg)
   if (ios > 0) then
      print *, 'ERROR: Failed reading &spectrum_params from ', trim(nml_file)
      print *, 'Details: ', trim(err_msg)
      stop 1
   endif
   close(u_nml)

   ! Resolve default filenames from job_name if omitted
   if (len_trim(dat_file) == 0)     dat_file     = trim(job_name)//'.dat'
   if (len_trim(frd_file) == 0)     frd_file     = trim(job_name)//'.frd'
   if (len_trim(out_frd_file) == 0) out_frd_file = trim(job_name)//'_nrl.frd'
   if (len_trim(out_vtu_file) == 0) out_vtu_file = trim(job_name)//'_nrl.vtu'
   if (len_trim(out_dat_file) == 0) out_dat_file = trim(job_name)//'_nrl.dat'

   do j = 1, 3
      if (axes(j) < 1 .or. axes(j) > 3) stop 'ERROR: Invalid axis in &nrl_params axes'
   enddo
   if (shock_dir < 1 .or. shock_dir > 3) stop 'ERROR: Invalid shock_dir in &spectrum_params'

   af_dir = [ACC1, ACC2, ACC3]
   vf_dir = [VEL1, VEL2, VEL3]

   print *, '======================================================'
   print *, ' NRL 1396 / CUSTOM SPECTRUM ANALYSIS FOR CALCULIX'
   print *, '======================================================'
   print *, 'NML File : ', trim(nml_file)
   print *, 'Job Name : ', trim(job_name)
   print *, 'DAT File : ', trim(dat_file)
   print *, 'FRD File : ', trim(frd_file)

   !---------------------------------------------------------
   ! 1. CalculiX .dat : frequencies, participation, eff. mass
   !---------------------------------------------------------
   call read_dat(dat_file, nmode, omega, freq, gam, eff)
   if (nmode <= 0) stop 'ERROR: No eigenvalue table found in .dat file'
   print *, 'Modes read from .dat: ', nmode

   !---------------------------------------------------------
   ! 2. Shock design values & modal scale factors
   !---------------------------------------------------------
   scl = 0.0_dp
   open(20, file=trim(csv_file), status='replace', action='write')

   if (.not. use_custom_spectrum) then
      nsets = 4
      set_labels = [character(len=12) :: 'FORE_AFT', 'VERTICAL', 'ATHWART', 'SRSS']

      do j = 1, 3
         write(20,*)
         write(20,'(A,I0,A)') 'DIRECTION: '//trim(direction(j))//' (model axis ', axes(j), ')'
         write(20,'(A)') &
            'Mode,Frequency_Hz,Weight_kips,' // &
            'Ao_g,Vo_in_s,Aa_g,Va_in_s,' // &
            'Acceleration_Limit,Velocity_Limit,Shock_g,' // &
            'Participation,Scale_in_per_unit_phi'

         do i = 1, nmode
            if (omega(i) <= 0.0_dp) stop 'ERROR: Non-positive modal frequency encountered'

            weight = eff(axes(j), i) * g / 1000.0_dp

            if (ACCD <= 0.0_dp) then
               ao = ACCA * (ACCB + weight) / (ACCC + weight)
            else
               ao = ACCA * ((ACCB + weight) * (ACCD + weight)) / ((ACCC + weight)**2)
            endif
            vo = VELA * (VELB + weight) / (VELC + weight)

            aa = af_dir(j) * ao
            va = vf_dir(j) * vo

            dacc = aa * g
            dvel = va * omega(i)

            da = min(dacc, dvel)
            if (apply_min_g) da = max(min_shock_g * g, da)

            scl(j, i) = gam(axes(j), i) * da / (omega(i)**2)

            write(20,'(I0,",",F12.4,",",F12.5,",",F12.4,",",F12.4,",", &
                 & F12.4,",",F12.4,",",F14.4,",",F14.4,",",F12.4,",", &
                 & ES14.6,",",ES14.6)') &
                 i, freq(i), weight, ao, vo, aa, va, dacc, dvel, da/g, &
                 gam(axes(j), i), scl(j, i)

            if (print_summary .and. weight > 0.5_dp) then
               print '(A,I4,2X,A,2X,F10.3,A,F9.3,A,F9.3,A)', &
                    'Mode ', i, direction(j), freq(i), ' Hz  W=', weight, &
                    ' kips  Shock=', da/g, ' g'
            endif
         enddo
      enddo

   else
      nsets = 1
      set_labels(1) = 'CUSTOM_SPEC'
      call read_spectrum(spectrum_file, nspec, spec_freq, spec_acc)

      write(20,'(A,I0,A)') 'CUSTOM SPECTRUM (model axis ', shock_dir, ')'
      write(20,'(A)') 'Mode,Frequency_Hz,Weight_kips,Spec_Input,Shock_g,Participation,Scale_in_per_unit_phi'

      do i = 1, nmode
         if (omega(i) <= 0.0_dp) stop 'ERROR: Non-positive modal frequency encountered'
         weight   = eff(shock_dir, i) * g / 1000.0_dp
         spec_val = interp_spectrum(freq(i), nspec, spec_freq, spec_acc, interp_type)
         da       = spec_val * spectrum_scale
         scl(1, i) = gam(shock_dir, i) * da / (omega(i)**2)

         write(20,'(I0,",",F12.4,",",F12.5,",",ES14.6,",",F12.4,",",ES14.6,",",ES14.6)') &
              i, freq(i), weight, spec_val, da/g, gam(shock_dir, i), scl(1, i)

         if (print_summary .and. weight > 0.5_dp) then
            print '(A,I4,2X,F10.3,A,F9.3,A,F9.3,A)', &
                 'Mode ', i, freq(i), ' Hz  W=', weight, ' kips  Shock=', da/g, ' g'
         endif
      enddo
   endif

   close(20)

   !---------------------------------------------------------
   ! 3. Parse mesh (2C, 3C) and modal fields from .frd
   !---------------------------------------------------------
   call load_lines(frd_file, nl, lines)

   ihead = 0
   do i = 1, nl
      if (index(lines(i), '1PSTEP') > 0) then
         ihead = i - 1
         exit
      endif
   enddo
   if (ihead <= 0) stop 'ERROR: No result blocks (1PSTEP) found in .frd'

   call parse_frd_mesh(ihead, lines, nn, nodeid, coords, nelem, elemid, etype, enodes)
   if (nn <= 0) stop 'ERROR: Could not read nodes (2C) from .frd'

   max_nid = maxval(nodeid)
   allocate(nid_to_idx(max_nid))
   nid_to_idx = 0
   do r = 1, nn
      nid_to_idx(nodeid(r)) = r
   enddo

   allocate(val(6, nn, nmode, 3), res(6, nn, nsets, 3))
   val = 0.0_dp
   res = 0.0_dp
   nfound = 0

   i = ihead + 1
   do while (i <= nl)
      k = index(lines(i), '100CL')
      if (k > 0) then
         mode = 0
         read(lines(i)(k+56:k+60), '(I5)', iostat=ios) mode
         if (ios /= 0) mode = 0

         qname = adjustl(lines(i+1)(4:13))
         iq = 0
         select case(trim(qname))
         case('DISP')
            iq = 1
         case('STRESS')
            iq = 2
         case('FORC')
            iq = 3
         end select

         j = i + 2
         do while (j <= nl .and. lines(j)(1:3) == ' -5')
            j = j + 1
         enddo

         if (iq > 0 .and. mode >= 1 .and. mode <= nmode) then
            nfound(iq) = nfound(iq) + 1
            do while (j <= nl .and. lines(j)(1:3) == ' -1')
               read(lines(j)(4:13), '(I10)') r
               if (r >= 1 .and. r <= max_nid) then
                  idx_map = nid_to_idx(r)
                  if (idx_map > 0) then
                     read(lines(j)(14:85), '(6E12.5)') val(1:6, idx_map, mode, iq)
                  endif
               endif
               j = j + 1
            enddo
         else
            do while (j <= nl .and. lines(j)(1:3) == ' -1')
               j = j + 1
            enddo
         endif
         i = j
      else
         i = i + 1
      endif
   enddo

   do iq = 1, 3
      if (nfound(iq) > 0 .and. nfound(iq) /= nmode) then
         print *, 'WARNING: ', trim(qnames(iq)), ' blocks found: ', nfound(iq), &
                  '  modes in .dat: ', nmode
      endif
   enddo

   !---------------------------------------------------------
   ! 4. Modal summation
   !---------------------------------------------------------
   if (.not. use_custom_spectrum) then
      do iq = 1, 3
         do d = 1, 3
            do r = 1, nn
               do c = 1, 6
                  rmax = 0.0_dp
                  ssum = 0.0_dp
                  do m = 1, nmode
                     x = abs(scl(d, m) * val(c, r, m, iq))
                     ssum = ssum + x * x
                     if (x > rmax) rmax = x
                  enddo
                  res(c, r, d, iq) = rmax + sqrt(max(ssum - rmax * rmax, 0.0_dp))
               enddo
            enddo
         enddo
         do r = 1, nn
            do c = 1, 6
               res(c, r, 4, iq) = sqrt(res(c, r, 1, iq)**2 + res(c, r, 2, iq)**2 + &
                                       res(c, r, 3, iq)**2)
            enddo
         enddo
      enddo
   else
      do iq = 1, 3
         do r = 1, nn
            do c = 1, 6
               rmax = 0.0_dp
               ssum = 0.0_dp
               asum = 0.0_dp
               do m = 1, nmode
                  x = abs(scl(1, m) * val(c, r, m, iq))
                  ssum = ssum + x * x
                  asum = asum + x
                  if (x > rmax) rmax = x
               enddo
               select case (trim(adjustl(comb_method)))
               case ('SRSS', 'srss')
                  res(c, r, 1, iq) = sqrt(ssum)
               case ('ABS', 'abs')
                  res(c, r, 1, iq) = asum
               case default
                  res(c, r, 1, iq) = rmax + sqrt(max(ssum - rmax * rmax, 0.0_dp))
               end select
            enddo
         enddo
      enddo
   endif

   !---------------------------------------------------------
   ! 5. Write output .frd
   !---------------------------------------------------------
   if (write_frd) then
      open(newunit=u_out, file=trim(out_frd_file), status='replace', action='write')
      do i = 1, ihead
         write(u_out,'(A)') trim(lines(i))
      enddo

      icount = 0
      do d = 1, nsets
         do iq = 1, 3
            if (nfound(iq) == 0) cycle
            icount = icount + 1
            call write_block(u_out, trim(qnames(iq)), iq, 100 + d, real(d, dp), &
                             d, icount, nn, nodeid, res(1:6, 1:nn, d, iq))
         enddo
      enddo
      write(u_out,'(A)') ' 9999'
      close(u_out)
   endif

   !---------------------------------------------------------
   ! 6. Write output .vtu (ParaView)
   !---------------------------------------------------------
   if (write_vtu) then
      call write_vtu_file(out_vtu_file, nn, nodeid, coords, nelem, etype, enodes, &
                          nid_to_idx, nsets, set_labels, nfound, res)
   endif

   !---------------------------------------------------------
   ! 7. Optional printed output (.dat and/or console eigenvectors)
   !---------------------------------------------------------
   if (print_eigenvectors) then
      print *
      print *, '--- MODAL EIGENVECTORS (DISP) ---'
      do m = 1, nmode
         print '(A,I4,A,F10.4,A)', 'Mode ', m, ' (f = ', freq(m), ' Hz):'
         do r = 1, nn
            print '(I10,3ES14.6)', nodeid(r), val(1:3, r, m, 1)
         enddo
      enddo
   endif

   if (print_nrl_dat) then
      call write_nrl_dat(out_dat_file, job_name, nmode, freq, gam, eff, scl, &
                         nsets, set_labels, nn, nodeid, nfound, res, &
                         print_eigenvectors, val)
   endif

   print *
   print *, 'Calculation complete.'
   print *, 'CSV Output : ', trim(csv_file)
   if (write_frd)     print *, 'FRD Output : ', trim(out_frd_file)
   if (write_vtu)     print *, 'VTU Output : ', trim(out_vtu_file)
   if (print_nrl_dat) print *, 'DAT Output : ', trim(out_dat_file)

contains

   !=========================================================
   ! Read eigenvalues, participation factors and effective
   ! modal mass from a CalculiX .dat file
   !=========================================================
   subroutine read_dat(fname, nmode, omega, freq, gam, eff)
      character(len=*), intent(in)  :: fname
      integer,          intent(out) :: nmode
      real(dp),         intent(out) :: omega(:), freq(:)
      real(dp),         intent(out) :: gam(:,:), eff(:,:)

      character(len=512) :: line
      integer  :: uu, ios, state, k
      real(dp) :: v(6)

      omega = 0.0_dp
      freq  = 0.0_dp
      gam   = 0.0_dp
      eff   = 0.0_dp
      nmode = 0
      state = 0

      open(newunit=uu, file=trim(fname), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print *, 'ERROR: Cannot open file: ', trim(fname)
         stop 1
      endif

      do
         read(uu,'(A)',iostat=ios) line
         if (ios /= 0) exit

         if (index(line,'E I G E N V A L U E') > 0) then
            if (nmode > 0) exit
            state = 1
            cycle
         endif
         if (index(line,'P A R T I C I P A T I O N') > 0) then
            state = 2
            cycle
         endif
         if (index(line,'E F F E C T I V E   M O D A L') > 0) then
            state = 3
            cycle
         endif
         if (index(line,'T O T A L   E F F E C T I V E') > 0) then
            state = 0
            cycle
         endif

         select case(state)
         case(1)
            k = 0
            read(line,*,iostat=ios) k, v(1), v(2), v(3), v(4)
            if (ios == 0 .and. k >= 1 .and. k <= size(omega)) then
               omega(k) = v(2)
               freq(k)  = v(3)
               nmode = max(nmode, k)
            endif
         case(2)
            k = 0
            read(line,*,iostat=ios) k, v(1), v(2), v(3)
            if (ios == 0 .and. k >= 1 .and. k <= size(omega)) then
               gam(1:3,k) = v(1:3)
            endif
         case(3)
            k = 0
            read(line,*,iostat=ios) k, v(1), v(2), v(3)
            if (ios == 0 .and. k >= 1 .and. k <= size(omega)) then
               eff(1:3,k) = v(1:3)
            endif
         end select
      enddo
      close(uu)
   end subroutine read_dat

   !=========================================================
   ! Read custom 1D spectrum (Frequency Hz, Amplitude)
   !=========================================================
   subroutine read_spectrum(fname, nspec, sfreq, sacc)
      character(len=*),      intent(in)  :: fname
      integer,               intent(out) :: nspec
      real(dp), allocatable, intent(out) :: sfreq(:), sacc(:)

      integer :: uu, ios, cnt
      real(dp) :: f_tmp, a_tmp
      character(len=256) :: line

      open(newunit=uu, file=trim(fname), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print *, 'ERROR: Cannot open spectrum_file: ', trim(fname)
         stop 1
      endif

      cnt = 0
      do
         read(uu,'(A)',iostat=ios) line
         if (ios /= 0) exit
         line = adjustl(line)
         if (len_trim(line) == 0 .or. line(1:1) == '#' .or. line(1:1) == '!') cycle
         read(line, *, iostat=ios) f_tmp, a_tmp
         if (ios == 0) cnt = cnt + 1
      enddo

      if (cnt < 2) stop 'ERROR: Custom spectrum file requires at least 2 data points'
      nspec = cnt
      allocate(sfreq(nspec), sacc(nspec))

      rewind(uu)
      cnt = 0
      do
         read(uu,'(A)',iostat=ios) line
         if (ios /= 0) exit
         line = adjustl(line)
         if (len_trim(line) == 0 .or. line(1:1) == '#' .or. line(1:1) == '!') cycle
         read(line, *, iostat=ios) f_tmp, a_tmp
         if (ios == 0) then
            cnt = cnt + 1
            sfreq(cnt) = f_tmp
            sacc(cnt)  = a_tmp
         endif
      enddo
      close(uu)
   end subroutine read_spectrum

   !=========================================================
   ! Interpolate custom spectrum (linear or log-log)
   !=========================================================
   function interp_spectrum(f, n, sfreq, sacc, mode_str) result(aval)
      real(dp),         intent(in) :: f
      integer,          intent(in) :: n
      real(dp),         intent(in) :: sfreq(n), sacc(n)
      character(len=*), intent(in) :: mode_str
      real(dp) :: aval

      integer :: i
      real(dp) :: t, lf, lf1, lf2, la1, la2

      if (f <= sfreq(1)) then
         aval = sacc(1)
         return
      elseif (f >= sfreq(n)) then
         aval = sacc(n)
         return
      endif

      do i = 1, n - 1
         if (f >= sfreq(i) .and. f <= sfreq(i+1)) then
            if (trim(adjustl(mode_str)) == 'loglog' .and. &
                sfreq(i) > 0.0_dp .and. sacc(i) > 0.0_dp .and. sacc(i+1) > 0.0_dp) then
               lf  = log(f)
               lf1 = log(sfreq(i))
               lf2 = log(sfreq(i+1))
               la1 = log(sacc(i))
               la2 = log(sacc(i+1))
               t   = (lf - lf1) / (lf2 - lf1)
               aval = exp(la1 + t * (la2 - la1))
            else
               t = (f - sfreq(i)) / (sfreq(i+1) - sfreq(i))
               aval = sacc(i) + t * (sacc(i+1) - sacc(i))
            endif
            return
         endif
      enddo
      aval = sacc(n)
   end function interp_spectrum

   !=========================================================
   ! Read whole FRD file into memory
   !=========================================================
   subroutine load_lines(fname, nl, lines)
      character(len=*), intent(in) :: fname
      integer, intent(out) :: nl
      character(len=132), allocatable, intent(out) :: lines(:)

      character(len=132) :: buf
      integer :: uu, ios, n

      open(newunit=uu, file=trim(fname), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print *, 'ERROR: Cannot open file: ', trim(fname)
         stop 1
      endif

      nl = 0
      do
         read(uu,'(A)',iostat=ios) buf
         if (ios /= 0) exit
         nl = nl + 1
      enddo

      allocate(lines(nl+5))
      lines = ' '
      rewind(uu)
      do n = 1, nl
         read(uu,'(A)') lines(n)
      enddo
      close(uu)
   end subroutine load_lines

   !=========================================================
   ! Parse 2C (nodes) and 3C (elements) from FRD header
   !=========================================================
   subroutine parse_frd_mesh(ihead, lines, nn, nodeid, coords, nelem, elemid, etype, enodes)
      integer,            intent(in)  :: ihead
      character(len=132), intent(in)  :: lines(:)
      integer,            intent(out) :: nn, nelem
      integer,  allocatable, intent(out) :: nodeid(:), elemid(:), etype(:), enodes(:,:)
      real(dp), allocatable, intent(out) :: coords(:,:)

      integer :: i, j, k, r, e, n_en, n_read, take

      nn = 0
      nelem = 0
      do i = 1, ihead
         k = index(lines(i), '2C')
         if (k > 0 .and. lines(i)(1:6) == '    2C') then
            read(lines(i)(25:36), '(I12)') nn
            allocate(nodeid(nn), coords(3, nn))
            r = 0
            j = i + 1
            do while (j <= ihead .and. lines(j)(1:3) == ' -1')
               r = r + 1
               if (r <= nn) then
                  read(lines(j)(4:13), '(I10)') nodeid(r)
                  read(lines(j)(14:49), '(3E12.5)') coords(1:3, r)
               endif
               j = j + 1
            enddo
         endif

         k = index(lines(i), '3C')
         if (k > 0 .and. lines(i)(1:6) == '    3C') then
            read(lines(i)(25:36), '(I12)') nelem
            allocate(elemid(nelem), etype(nelem), enodes(20, nelem))
            enodes = 0
            e = 0
            j = i + 1
            do while (j <= ihead .and. lines(j)(1:3) /= ' -3')
               if (lines(j)(1:3) == ' -1') then
                  e = e + 1
                  read(lines(j)(4:13), '(I10)') elemid(e)
                  read(lines(j)(14:18), '(I5)')  etype(e)
                  n_en = frd_elem_nodes(etype(e))
                  n_read = 0
                  j = j + 1
                  do while (j <= ihead .and. lines(j)(1:3) == ' -2' .and. n_read < n_en)
                     take = min(10, n_en - n_read)
                     read(lines(j)(4:3+10*take), '(10I10)') enodes(n_read+1:n_read+take, e)
                     n_read = n_read + take
                     j = j + 1
                  enddo
               else
                  j = j + 1
               endif
            enddo
         endif
      enddo
   end subroutine parse_frd_mesh

   !=========================================================
   ! Map CalculiX FRD element type to node count
   !=========================================================
   integer function frd_elem_nodes(ccx_type)
      integer, intent(in) :: ccx_type
      select case (ccx_type)
      case (1);  frd_elem_nodes = 8    ! C3D8
      case (2);  frd_elem_nodes = 6    ! C3D6
      case (3);  frd_elem_nodes = 4    ! C3D4
      case (4);  frd_elem_nodes = 20   ! C3D20
      case (5);  frd_elem_nodes = 15   ! C3D15
      case (6);  frd_elem_nodes = 10   ! C3D10
      case (7);  frd_elem_nodes = 3    ! S3
      case (8);  frd_elem_nodes = 6    ! S6
      case (9);  frd_elem_nodes = 4    ! S4
      case (10); frd_elem_nodes = 8    ! S8
      case (11); frd_elem_nodes = 2    ! B31
      case (12); frd_elem_nodes = 3    ! B32
      case default; frd_elem_nodes = 0
      end select
   end function frd_elem_nodes

   !=========================================================
   ! Map CalculiX FRD element type to VTK cell type
   !=========================================================
   integer function frd_to_vtk_type(ccx_type)
      integer, intent(in) :: ccx_type
      select case (ccx_type)
      case (1);  frd_to_vtk_type = 12   ! VTK_HEXAHEDRON
      case (2);  frd_to_vtk_type = 13   ! VTK_WEDGE
      case (3);  frd_to_vtk_type = 10   ! VTK_TETRA
      case (4);  frd_to_vtk_type = 25   ! VTK_QUADRATIC_HEXAHEDRON
      case (5);  frd_to_vtk_type = 26   ! VTK_QUADRATIC_WEDGE
      case (6);  frd_to_vtk_type = 24   ! VTK_QUADRATIC_TETRA
      case (7);  frd_to_vtk_type = 5    ! VTK_TRIANGLE
      case (8);  frd_to_vtk_type = 22   ! VTK_QUADRATIC_TRIANGLE
      case (9);  frd_to_vtk_type = 9    ! VTK_QUAD
      case (10); frd_to_vtk_type = 23   ! VTK_QUADRATIC_QUAD
      case (11); frd_to_vtk_type = 3    ! VTK_LINE
      case (12); frd_to_vtk_type = 21   ! VTK_QUADRATIC_EDGE
      case default; frd_to_vtk_type = 1
      end select
   end function frd_to_vtk_type

   !=========================================================
   ! Write ParaView XML UnstructuredGrid (.vtu)
   !=========================================================
   subroutine write_vtu_file(fname, nn, nodeid, coords, nelem, etype, enodes, &
                             nid_to_idx, nsets, set_labels, nfound, res)
      character(len=*), intent(in) :: fname
      integer,          intent(in) :: nn, nelem, nsets
      integer,          intent(in) :: nodeid(nn), etype(nelem), enodes(20, nelem)
      integer,          intent(in) :: nid_to_idx(:), nfound(3)
      real(dp),         intent(in) :: coords(3, nn), res(:,:,:,:)
      character(len=*), intent(in) :: set_labels(:)

      integer :: uu, r, e, d, k, n_en, offset, vtk_t
      integer :: conn(20)

      open(newunit=uu, file=trim(fname), status='replace', action='write')

      write(uu,'(A)') '<?xml version="1.0"?>'
      write(uu,'(A)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
      write(uu,'(A)') '  <UnstructuredGrid>'
      write(uu,'(A,I0,A,I0,A)') '    <Piece NumberOfPoints="', nn, '" NumberOfCells="', nelem, '">'

      ! --- Points ---
      write(uu,'(A)') '      <Points>'
      write(uu,'(A)') '        <DataArray type="Float64" NumberOfComponents="3" format="ascii">'
      do r = 1, nn
         write(uu,'(8X,3ES16.8)') coords(1:3, r)
      enddo
      write(uu,'(A)') '        </DataArray>'
      write(uu,'(A)') '      </Points>'

      ! --- Cells ---
      write(uu,'(A)') '      <Cells>'
      write(uu,'(A)') '        <DataArray type="Int32" Name="connectivity" format="ascii">'
      do e = 1, nelem
         n_en = frd_elem_nodes(etype(e))
         do k = 1, n_en
            conn(k) = nid_to_idx(enodes(k, e)) - 1  ! 0-based VTK node index
         enddo
         write(uu,'(8X,20(I0,1X))') conn(1:n_en)
      enddo
      write(uu,'(A)') '        </DataArray>'

      write(uu,'(A)') '        <DataArray type="Int32" Name="offsets" format="ascii">'
      offset = 0
      do e = 1, nelem
         offset = offset + frd_elem_nodes(etype(e))
         write(uu,'(8X,I0)') offset
      enddo
      write(uu,'(A)') '        </DataArray>'

      write(uu,'(A)') '        <DataArray type="UInt8" Name="types" format="ascii">'
      do e = 1, nelem
         vtk_t = frd_to_vtk_type(etype(e))
         write(uu,'(8X,I0)') vtk_t
      enddo
      write(uu,'(A)') '        </DataArray>'
      write(uu,'(A)') '      </Cells>'

      ! --- PointData ---
      write(uu,'(A)') '      <PointData>'
      write(uu,'(A)') '        <DataArray type="Int32" Name="NodeID" format="ascii">'
      do r = 1, nn
         write(uu,'(8X,I0)') nodeid(r)
      enddo
      write(uu,'(A)') '        </DataArray>'

      do d = 1, nsets
         if (nfound(1) > 0) then
            write(uu,'(A)') '        <DataArray type="Float64" Name="DISP_'//trim(set_labels(d))// &
                            '" NumberOfComponents="3" format="ascii">'
            do r = 1, nn
               write(uu,'(8X,3ES16.8)') res(1:3, r, d, 1)
            enddo
            write(uu,'(A)') '        </DataArray>'
         endif

         if (nfound(2) > 0) then
            write(uu,'(A)') '        <DataArray type="Float64" Name="STRESS_'//trim(set_labels(d))// &
                            '" NumberOfComponents="6" format="ascii">'
            do r = 1, nn
               write(uu,'(8X,6ES16.8)') res(1:6, r, d, 2)
            enddo
            write(uu,'(A)') '        </DataArray>'
         endif

         if (nfound(3) > 0) then
            write(uu,'(A)') '        <DataArray type="Float64" Name="FORC_'//trim(set_labels(d))// &
                            '" NumberOfComponents="3" format="ascii">'
            do r = 1, nn
               write(uu,'(8X,3ES16.8)') res(1:3, r, d, 3)
            enddo
            write(uu,'(A)') '        </DataArray>'
         endif
      enddo

      write(uu,'(A)') '      </PointData>'
      write(uu,'(A)') '    </Piece>'
      write(uu,'(A)') '  </UnstructuredGrid>'
      write(uu,'(A)') '</VTKFile>'
      close(uu)
   end subroutine write_vtu_file

   !=========================================================
   ! Write optional printed output (.dat)
   !=========================================================
   subroutine write_nrl_dat(fname, job, nmode, freq, gam, eff, scl, &
                            nsets, set_labels, nn, nodeid, nfound, res, &
                            inc_eig, val)
      character(len=*), intent(in) :: fname, job
      integer,          intent(in) :: nmode, nsets, nn, nodeid(nn), nfound(3)
      real(dp),         intent(in) :: freq(:), gam(:,:), eff(:,:), scl(:,:)
      real(dp),         intent(in) :: res(:,:,:,:), val(:,:,:,:)
      character(len=*), intent(in) :: set_labels(:)
      logical,          intent(in) :: inc_eig

      integer :: uu, m, d, r

      open(newunit=uu, file=trim(fname), status='replace', action='write')
      write(uu,'(A)') '=================================================================='
      write(uu,'(A)') ' CALCULIX NRL 1396 / SHOCK RESPONSE PRINTED OUTPUT: '//trim(job)
      write(uu,'(A)') '=================================================================='
      write(uu,*)
      write(uu,'(A)') 'MODE   FREQ(Hz)     GAM_X        GAM_Y        GAM_Z       EFF_M_X      EFF_M_Y      EFF_M_Z'
      do m = 1, nmode
         write(uu,'(I4,F11.4,6ES13.5)') m, freq(m), gam(1:3,m), eff(1:3,m)
      enddo

      if (inc_eig) then
         write(uu,*)
         write(uu,'(A)') '--- MODAL EIGENVECTORS (DISP) ---'
         do m = 1, nmode
            write(uu,'(A,I4,A,F10.4,A)') 'Mode ', m, ' (f = ', freq(m), ' Hz)'
            do r = 1, nn
               write(uu,'(I10,3ES14.6)') nodeid(r), val(1:3, r, m, 1)
            enddo
         enddo
      endif

      do d = 1, nsets
         write(uu,*)
         write(uu,'(A)') '=================================================================='
         write(uu,'(A)') ' SHOCK RESPONSE SET: '//trim(set_labels(d))
         write(uu,'(A)') '=================================================================='
         if (nfound(1) > 0) then
            write(uu,'(A)') '    NODE        D1            D2            D3'
            do r = 1, nn
               write(uu,'(I8,3ES14.6)') nodeid(r), res(1:3, r, d, 1)
            enddo
         endif
         if (nfound(2) > 0) then
            write(uu,*)
            write(uu,'(A)') '    NODE       SXX           SYY           SZZ           SXY           SYZ           SZX'
            do r = 1, nn
               write(uu,'(I8,6ES14.6)') nodeid(r), res(1:6, r, d, 2)
            enddo
         endif
         if (nfound(3) > 0) then
            write(uu,*)
            write(uu,'(A)') '    NODE        F1            F2            F3'
            do r = 1, nn
               write(uu,'(I8,3ES14.6)') nodeid(r), res(1:3, r, d, 3)
            enddo
         endif
      enddo
      close(uu)
   end subroutine write_nrl_dat

   !=========================================================
   ! Write one CalculiX .frd result block
   !=========================================================
   subroutine write_block(uu, qn, iq, setid, dval, nstep, cnt, nn, nodeid, dat)
      integer,          intent(in) :: uu, iq, setid, nstep, cnt, nn
      integer,          intent(in) :: nodeid(nn)
      character(len=*), intent(in) :: qn
      real(dp),         intent(in) :: dval
      real(dp),         intent(in) :: dat(6,nn)

      character(len=8) :: cname(6), q8, all8
      integer :: ia(6), ib(6), ic(6), ncomp, rr, cc
      real(dp) :: tmp(6)

      q8 = qn
      all8 = 'ALL'

      select case(iq)
      case(1)
         cname = [character(len=8) :: 'D1','D2','D3','D4','D5','D6']
         ia = [2,2,2,1,1,1]
         ib = [1,2,3,0,0,0]
         ic = [0,0,0,0,0,0]
         ncomp = 7
      case(2)
         cname = [character(len=8) :: 'SXX','SYY','SZZ','SXY','SYZ','SZX']
         ia = [4,4,4,4,4,4]
         ib = [1,2,3,1,2,3]
         ic = [1,2,3,2,3,1]
         ncomp = 6
      case default
         cname = [character(len=8) :: 'F1','F2','F3','F4','F5','F6']
         ia = [2,2,2,1,1,1]
         ib = [1,2,3,0,0,0]
         ic = [0,0,0,0,0,0]
         ncomp = 7
      end select

      write(uu,'(4X,A6,I26,2I12,10X)') '1PSTEP', cnt, 1, 1
      write(uu,'(4X,A4,ES28.6,34X)')   '1PGM', 1.0_dp
      write(uu,'(4X,A4,ES28.6,34X)')   '1PGK', 0.0_dp
      write(uu,'(4X,A5,I27,34X)')      '1PHID', -1
      write(uu,'(4X,A6,I26,34X)')      '1PSUBC', 0
      write(uu,'(4X,A6,I26,34X)')      '1PMODE', nstep

      write(uu,'("  100CL",I5,F12.8,I12,20X,I2,I5,"MODAL     ",I2)') &
           setid, dval, nn, 2, nstep, 1

      write(uu,'(" -4  ",A8,2I5)') q8, ncomp, 1
      do cc = 1, 6
         write(uu,'(" -5  ",A8,4I5)') cname(cc), 1, ia(cc), ib(cc), ic(cc)
      enddo
      if (iq /= 2) write(uu,'(" -5  ",A8,5I5,"ALL")') all8, 1, 2, 0, 0, 1

      do rr = 1, nn
         tmp = dat(1:6,rr)
         where (abs(tmp) < 1.0e-30_dp) tmp = 0.0_dp
         write(uu,'(" -1",I10,6ES12.5)') nodeid(rr), tmp
      enddo

      write(uu,'(" -3")')
   end subroutine write_block

end program nrl1396_calculix