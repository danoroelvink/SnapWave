module snapwave_boundaries
   !
   use snapwave_log
   !
contains
   !
   subroutine read_boundary_data()
      !
      ! Reads bnd, bhs, spw etc. files
      !Boundary conditions > lever tp, Hs en wave dir aand (ook dirspr?) en zet om naar spectrum op de randcellen (ntheta, nsigma) > JONSWAP met gamma als user waarde
      !Of tijdseries als bij FM > block per punt? > voorkeur van Maarten. tim-file

      !Voor b.c., sp2 files van XBeach code kopieren?    > een binarire file aanhouden > alvast een version header toevoegen oid
      !Maken matlab converter van sp2 naar binair
      !
      use snapwave_data
      !
      implicit none
      !
      nwbnd = 0
      ntwbnd = 0
      itwbndlast = 2
      itwindbndlast = 2
      !
      if (jonswapfile /= '') then
         !
         ! Read data from timeseries in single point
         !
         call read_boundary_data_singlepoint()
         !
      else
         !
         ! Read space- and time-varying data
         !
         call read_boundary_data_timeseries()
         !
      end if
      !
      ! Compute reference table between wave nwbd boundary support points and grid boundary points
      !
      call find_boundary_indices()
      !
   end subroutine read_boundary_data
!
   subroutine read_boundary_data_singlepoint()
      !
      ! Reads jonswap and water level file for single point
      ! t(s) Hm0 Tp dir ms zst
      !
      use snapwave_data
      !
      implicit none
      !
      integer :: irec
      integer :: nrec
      integer :: ier
      real*4 :: dum
      !
      call writelog('ls', 'Reading boundary file '//trim(jonswapfile)//' ...')
      !
      ! Read jonswap wave time series
      !
      open (11, file=jonswapfile, status='old', iostat=ier)
      if (ier /= 0) call halt_program('could not open jonswapfile '//trim(jonswapfile))
      irec = 0
      ier = 0
      do while (ier == 0)
         read (11, *, iostat=ier) dum
         irec = irec + 1
      end do
      rewind (11)
      nrec = irec - 1
      if (nrec == 0) call halt_program('jonswapfile '//trim(jonswapfile)//' contains no data')
      !
      allocate (t_bwv(nrec))
      allocate (hs_bwv(1, nrec))
      allocate (tp_bwv(1, nrec))
      allocate (wd_bwv(1, nrec))
      allocate (ds_bwv(1, nrec))
      allocate (zs_bwv(1, nrec))
      !
      do irec = 1, nrec
         read (11, *, iostat=ier) t_bwv(irec), hs_bwv(1, irec), tp_bwv(1, irec), wd_bwv(1, irec), ds_bwv(1, irec), zs_bwv(1, irec)
         if (ier /= 0) call halt_program('error reading line '//num2str(irec)//' of jonswapfile '//trim(jonswapfile)// &
                                         ' (expected 6 columns: t Hm0 Tp dir dirspr zs)')
      end do
      !
      call log_boundary_series('jonswapfile', nrec)
      !
      wd_bwv = (270.0 - wd_bwv) * deg2rad
      ds_bwv = ds_bwv * deg2rad

      !
      close (11)
      !
      nwbnd = 1
      !
      allocate (hst_bwv(nwbnd))
      allocate (tpt_bwv(nwbnd))
      allocate (wdt_bwv(nwbnd))
      allocate (dst_bwv(nwbnd))
      allocate (zst_bwv(nwbnd))
      allocate (eet_bwv(ntheta, nwbnd))
      !
      ntwbnd = nrec
      !
   end subroutine read_boundary_data_singlepoint
!
   subroutine read_boundary_data_timeseries()
      !
      ! Reads bnd, bhs, spw etc. files
      !Boundary conditions > lever tp, Hs en wave dir aand (ook dirspr?) en zet om naar spectrum op de randcellen (ntheta, nsigma) > JONSWAP met gamma als user waarde
      !
      use snapwave_data
      !
      implicit none
      !
      integer n, stat, ncol
      !
      real * 4 dummy
      real * 4, dimension(:), allocatable :: tcheck
      !
      ! Read wave boundaries
      !
      if (bndfile(1:4) /= 'none') then ! Normal ascii input files
         ! temporarily use this input of hs/tp/wavdir/dirspr in separate files, later change to DFM type tim-files
         !
         call writelog('ls', 'Reading wave boundary locations from '//trim(bndfile)//' ...')
         !
         open (500, file=trim(bndfile), status='old', iostat=stat) !as in bwvfile of SFINCS
         if (stat /= 0) call halt_program('could not open bndfile '//trim(bndfile))
         do while (.true.)
            read (500, *, iostat=stat) dummy
            if (stat < 0) exit
            nwbnd = nwbnd + 1
         end do
         rewind (500)
         if (nwbnd == 0) then
            call halt_program('bndfile '//trim(bndfile)//' contains no boundary points. '// &
                              'Without boundary points no wave conditions or water levels are imposed '// &
                              '(water depth would be hmin everywhere).')
         end if
         allocate (x_bwv(nwbnd))
         allocate (y_bwv(nwbnd))
         do n = 1, nwbnd
            read (500, *, iostat=stat) x_bwv(n), y_bwv(n)
            if (stat /= 0) call halt_program('error reading point '//num2str(n)//' (x y) from bndfile '//trim(bndfile))
         end do
         close (500)
         call writelog('ls', '   '//num2str(nwbnd)//' boundary points, x from '//num2str(minval(x_bwv))//' to '// &
                             num2str(maxval(x_bwv))//', y from '//num2str(minval(y_bwv))//' to '//num2str(maxval(y_bwv)))
         !
         ! Read wave boundaries
         !
         call writelog('ls', 'Reading wave boundary time series ...')
         !
         ! Number of times from the bhs file; all other files must have the same times
         !
         call count_rows_columns(bhsfile, 'bhsfile', ntwbnd, ncol)
         if (ntwbnd == 0) call halt_program('bhsfile '//trim(bhsfile)//' contains no data')
         !
         allocate (t_bwv(ntwbnd))
         allocate (tcheck(ntwbnd))
         !
         allocate (hst_bwv(nwbnd))
         allocate (tpt_bwv(nwbnd))
         allocate (wdt_bwv(nwbnd))
         allocate (dst_bwv(nwbnd))
         allocate (zst_bwv(nwbnd))
         allocate (eet_bwv(ntheta, nwbnd))
         !
         allocate (hs_bwv(nwbnd, ntwbnd))
         allocate (tp_bwv(nwbnd, ntwbnd))
         allocate (wd_bwv(nwbnd, ntwbnd))
         allocate (ds_bwv(nwbnd, ntwbnd))
         allocate (zs_bwv(nwbnd, ntwbnd))
         !
         ! Hs (significant wave height); times in btp, bwd, bds and bzs files must be the same as in bhs file
         !
         call read_series_file(bhsfile, 'bhsfile', t_bwv, hs_bwv)
         call read_series_file(btpfile, 'btpfile', tcheck, tp_bwv)
         call compare_times(tcheck, 'btpfile', btpfile)
         call read_series_file(bwdfile, 'bwdfile', tcheck, wd_bwv)
         call compare_times(tcheck, 'bwdfile', bwdfile)
         call read_series_file(bdsfile, 'bdsfile', tcheck, ds_bwv)
         call compare_times(tcheck, 'bdsfile', bdsfile)
         call read_series_file(bzsfile, 'bzsfile', tcheck, zs_bwv)
         call compare_times(tcheck, 'bzsfile', bzsfile)
         deallocate (tcheck)
         !
         call log_boundary_series('bhsfile', ntwbnd)
         !
         ! Convert to cartesian, going-to, radians
         !
         wd_bwv = (270.0 - wd_bwv) * deg2rad
         ds_bwv = ds_bwv * deg2rad
         !
      end if
      !
   end subroutine read_boundary_data_timeseries
!
   subroutine check_sector_for_boundary_directions()
      !
      ! Each boundary spectrum is centred on its point's direction and spans +/- 90 degrees of it, while a limited
      ! sector is centred on the Hs-weighted mean boundary direction. If a boundary spectrum does not fit in the
      ! sector (a direction more than sector/2 - 90 degrees from the mean, plus half a bin), its energy would be
      ! cut or, with no bin left, undefined: then use sector = 360. Called before the directional grid is made.
      !
      use snapwave_data
      !
      implicit none
      !
      integer :: nrows, ncols, nrows_hs, ncols_hs, npts, lunwd, lunhs, itb, stat
      real*4 :: tdum, wdmean, maxdev, limit
      real*4, dimension(:), allocatable :: wd, hs
      !
      if (sector >= 360.0) return
      if (jonswapfile /= '' .or. bndfile(1:4) == 'none') return ! one boundary point, or none
      !
      call count_rows_columns(bwdfile, 'bwdfile', nrows, ncols)
      call count_rows_columns(bhsfile, 'bhsfile', nrows_hs, ncols_hs)
      if (nrows /= nrows_hs .or. ncols /= ncols_hs) return ! reported when the boundary files are read
      npts = ncols - 1
      if (npts < 2) return
      !
      allocate (wd(npts))
      allocate (hs(npts))
      maxdev = 0.0
      open (newunit=lunwd, file=trim(bwdfile), status='old', action='read')
      open (newunit=lunhs, file=trim(bhsfile), status='old', action='read')
      do itb = 1, nrows
         read (lunwd, *, iostat=stat) tdum, wd
         if (stat /= 0) exit
         read (lunhs, *, iostat=stat) tdum, hs
         if (stat /= 0) exit
         wd = (270.0 - wd) * deg2rad
         if (sum(hs) > 0.0) then
            wdmean = atan2(sum(sin(wd) * hs), sum(cos(wd) * hs))
         else
            wdmean = atan2(sum(sin(wd)), sum(cos(wd)))
         end if
         maxdev = max(maxdev, maxval(abs(modulo(wd - wdmean + pi, 2.0 * pi) - pi)))
      end do
      close (lunwd)
      close (lunhs)
      deallocate (wd, hs)
      !
      limit = (0.5 * sector - 90.0 + 0.5 * dtheta) * deg2rad ! sector and dtheta still in degrees here
      if (maxdev > limit) then
         call writewarning('boundary directions differ from their mean by up to '//num2str(maxdev * rad2deg)// &
                           ' degrees: the boundary spectra (+/- 90 degrees of each direction) do not fit in sector = '// &
                           num2str(sector)//', using sector = 360')
         sector = 360.0
      end if
      !
   end subroutine check_sector_for_boundary_directions
   !
   subroutine count_rows_columns(filename, keyword, nrows, ncols)
      !
      ! Count data rows and the number of columns in the first row of an ascii file
      !
      character(len=*), intent(in) :: filename, keyword
      integer, intent(out) :: nrows, ncols
      character(len=100000) :: line
      integer :: lun, stat, i
      logical :: inword
      !
      nrows = 0
      ncols = 0
      open (newunit=lun, file=trim(filename), status='old', action='read', iostat=stat)
      if (stat /= 0) call halt_program('could not open '//trim(keyword)//' '//trim(filename))
      do while (.true.)
         read (lun, '(a)', iostat=stat) line
         if (stat /= 0) exit
         if (len_trim(line) == 0) cycle
         nrows = nrows + 1
         if (nrows == 1) then
            inword = .false.
            do i = 1, len_trim(line)
               if (index(' ,'//achar(9), line(i:i)) > 0) then
                  inword = .false.
               elseif (.not. inword) then
                  inword = .true.
                  ncols = ncols + 1
               end if
            end do
         end if
      end do
      close (lun)
      !
   end subroutine count_rows_columns
   !
   subroutine read_series_file(filename, keyword, tser, values)
      !
      ! Read a boundary time series file: time followed by one value per boundary point
      !
      use snapwave_data, only: nwbnd, ntwbnd
      !
      character(len=*), intent(in) :: filename, keyword
      real*4, dimension(:), intent(out) :: tser
      real*4, dimension(:, :), intent(out) :: values
      integer :: lun, stat, itb, ib, nrows, ncols
      !
      call count_rows_columns(filename, keyword, nrows, ncols)
      if (ncols /= nwbnd + 1) then
         call halt_program(trim(keyword)//' '//trim(filename)//' has '//num2str(ncols)//' columns, but '// &
                           num2str(nwbnd + 1)//' are expected (time + one column for each of the '// &
                           num2str(nwbnd)//' points in bndfile)')
      end if
      if (nrows /= ntwbnd) then
         call halt_program(trim(keyword)//' '//trim(filename)//' has '//num2str(nrows)//' rows, but bhsfile has '// &
                           num2str(ntwbnd)//'; all boundary files must have the same times')
      end if
      open (newunit=lun, file=trim(filename), status='old', action='read')
      do itb = 1, ntwbnd
         read (lun, *, iostat=stat) tser(itb), (values(ib, itb), ib=1, nwbnd)
         if (stat /= 0) call halt_program('error reading row '//num2str(itb)//' of '//trim(keyword)//' '//trim(filename))
      end do
      close (lun)
      call writelog('l', '   '//keyword//' '//trim(filename)//': '//num2str(ntwbnd)//' times, values from '// &
                         num2str(minval(values))//' to '//num2str(maxval(values)))
      !
   end subroutine read_series_file
   !
   subroutine compare_times(tcheck, keyword, filename)
      !
      use snapwave_data, only: t_bwv, ntwbnd
      !
      real*4, dimension(:), intent(in) :: tcheck
      character(len=*), intent(in) :: keyword, filename
      integer :: itb
      !
      do itb = 1, ntwbnd
         if (abs(tcheck(itb) - t_bwv(itb)) > max(1.0, 1.0e-6 * abs(t_bwv(itb)))) then
            call halt_program('time in row '//num2str(itb)//' of '//trim(keyword)//' '//trim(filename)//' ('// &
                              num2str(tcheck(itb))//') differs from bhsfile ('//num2str(t_bwv(itb))//')')
         end if
      end do
      !
   end subroutine compare_times
   !
   subroutine log_boundary_series(keyword, ntimes)
      !
      ! Report time coverage and value ranges of the boundary conditions; warn for suspicious values
      !
      use snapwave_data, only: t_bwv, hs_bwv, tp_bwv, wd_bwv, ds_bwv, zs_bwv, tstart, tstop
      !
      character(len=*), intent(in) :: keyword
      integer, intent(in) :: ntimes
      integer :: itb
      !
      call writelog('ls', '   '//num2str(ntimes)//' times, from t = '//num2str(t_bwv(1))//' to '// &
                          num2str(t_bwv(ntimes))//' s after tref')
      call writelog('ls', '   Hm0    : '//num2str(minval(hs_bwv))//' to '//num2str(maxval(hs_bwv))//' m')
      call writelog('ls', '   Tp     : '//num2str(minval(tp_bwv))//' to '//num2str(maxval(tp_bwv))//' s')
      call writelog('ls', '   dir    : '//num2str(minval(wd_bwv))//' to '//num2str(maxval(wd_bwv))//' deg (nautical)')
      call writelog('ls', '   dirspr : '//num2str(minval(ds_bwv))//' to '//num2str(maxval(ds_bwv))//' deg')
      call writelog('ls', '   zs     : '//num2str(minval(zs_bwv))//' to '//num2str(maxval(zs_bwv))//' m')
      !
      do itb = 2, ntimes
         if (t_bwv(itb) <= t_bwv(itb - 1)) then
            call halt_program(trim(keyword)//': times are not increasing at row '//num2str(itb))
         end if
      end do
      if (t_bwv(1) > tstart) call writewarning('boundary time series starts (t = '//num2str(t_bwv(1))// &
                                               ' s) after tstart (t = '//num2str(tstart)//' s)')
      if (t_bwv(ntimes) < tstop) call writewarning('boundary time series ends (t = '//num2str(t_bwv(ntimes))// &
                                                   ' s) before tstop (t = '//num2str(tstop)//' s)')
      if (minval(hs_bwv) < 0.0) call writewarning('negative wave heights in boundary conditions')
      if (minval(tp_bwv) <= 0.0) call writewarning('zero or negative wave periods in boundary conditions')
      if (maxval(ds_bwv) > 0.0 .and. maxval(ds_bwv) < 2.0) &
         call writewarning('directional spreading is at most '//num2str(maxval(ds_bwv))// &
                           ' - it should be given in degrees, not radians')
      if (minval(wd_bwv) < -360.0 .or. maxval(wd_bwv) > 720.0) &
         call writewarning('wave directions outside the expected range (nautical degrees)')
      !
   end subroutine log_boundary_series
   !
   subroutine find_boundary_indices()
      use snapwave_data
      use omp_lib
      implicit none
      !
      ! For each grid boundary point (kcs=2) :
      !
      ! Determine indices and weights of boundary points
      ! For tide and surge, these are the indices and weights of the points in the bnd file
      ! For waves, these are the indices and weights of the points in the cst file
      !
      integer :: k, ib1, ib2, ic, i
      real :: xgb, ygb, dst1, dst2, dst
      integer, allocatable :: temp_indices(:)

      if (nwbnd > 0) then ! Only check nwbnd; nb is recomputed
         ! First pass: count boundary points and store indices
         allocate (temp_indices(no_nodes))
         nb = 0
         do k = 1, no_nodes
            !
            ! Check if this point is a boundary point
            !
            if (msk(k) == 2) then
               nb = nb + 1
               temp_indices(nb) = k
            end if
         end do
         !
         call writelog('ls', '   '//num2str(nb)//' grid nodes are wave boundary nodes (inside encfile)')
         if (nb == 0) then
            call writewarning('there are '//num2str(nwbnd)//' boundary points, but no grid boundary nodes '// &
                              'lie inside the enclosure polygon (encfile '//trim(encfile)//'): no waves enter the grid')
         end if
         !
         ! Count number of boundary points
         !
         ! Allocate boundary arrays
         !
         ! Water levels at boundary
         !
         ! Wave arrays
         !
         ! Allocate arrays with exact size
         allocate (ind1_bwv_cst(nb))
         allocate (ind2_bwv_cst(nb))
         allocate (fac_bwv_cst(nb))
         !
         ! Find two closest boundary condition points for each boundary point
         ! And the two closest coastline points
         !
         ! Second pass: parallel computation of boundary data
         !$omp parallel do private(i, k, xgb, ygb, ic, dst, dst1, dst2, ib1, ib2) schedule(dynamic)
         do i = 1, nb
            k = temp_indices(i)
            nmindbnd(i) = k
            xgb = x(k)
            ygb = y(k)
            !
            ! Indices and weights for wave boundaries
            !
            if (nwbnd > 1) then
               dst1 = 1.0e10
               dst2 = 1.0e10
               ib1 = 0
               ib2 = 0
               !
               ! Loop through all water level boundary points
               !
               do ic = 1, nwbnd
                  !
                  ! Compute distance of this point to grid boundary point
                  !
                  dst = sqrt((x_bwv(ic) - xgb)**2 + (y_bwv(ic) - ygb)**2)
                  if (dst < dst1) then
                     !
                     ! Nearest point found
                     !
                     dst2 = dst1
                     ib2 = ib1
                     dst1 = dst
                     ib1 = ic
                  elseif (dst < dst2) then
                     !
                     ! Second nearest point found
                     !
                     dst2 = dst
                     ib2 = ic
                  end if
               end do
               ind1_bwv_cst(i) = ib1
               ind2_bwv_cst(i) = ib2
               fac_bwv_cst(i) = dst2 / (dst1 + dst2)
            else
               ind1_bwv_cst(i) = 1
               ind2_bwv_cst(i) = 1
               fac_bwv_cst(i) = 1.0
            end if
         end do
         !$omp end parallel do
         !
         ! Report the largest distance between a grid boundary node and its nearest boundary point
         !
         if (nwbnd > 1) then
            dst1 = 0.0
            do i = 1, nb
               k = temp_indices(i)
               dst = sqrt((x_bwv(ind1_bwv_cst(i)) - x(k))**2 + (y_bwv(ind1_bwv_cst(i)) - y(k))**2)
               dst1 = max(dst1, dst)
            end do
            if (sferic == 1) then
               call writelog('ls', '   largest distance from a grid boundary node to the nearest boundary point: '// &
                                   num2str(dst1)//' deg')
            else
               call writelog('ls', '   largest distance from a grid boundary node to the nearest boundary point: '// &
                                   num2str(dst1)//' m')
            end if
         end if
         !
         deallocate (temp_indices)
      else
         call writelog('ls', '   no wave boundary points: no waves imposed at the grid boundary')
      end if
   end subroutine find_boundary_indices
!
   subroutine update_boundary_conditions(t)
      !
      ! Update all wave boundary conditions
      !
      use snapwave_data
      !
      implicit none
      !
      real*8, intent(in) :: t
      !
      if (verbose == 1) call writelog('s', 'Update boundary conditions ...')
      !
      ! Update boundary conditions at boundary points
      !
      call update_boundary_points(t)
      !
      ! Update wind forcing
      !
      if (wind == 1) then
         call update_wind_field(t)
      end if
      !
      ! Update the upwind neighbours on 360 dir-grid given the updated wind direction
      !
      !call update_upwind_neigbours_wind()
      !
      ! Make directional grid around boundary mean wave/wind direction
      !
      thetamean = wdmean_bwv
      if (ntwbnd > 0 .AND. wind==0) then
         call make_theta_grid(wdmean_bwv)
      else
         thetamean = u10dmean
         call make_theta_grid(u10dmean)
      end if
      !
      ! Build spectra on the boundary support points
      !
      call build_boundary_support_points_spectra()
      !
      ! Update boundary conditions at grid points
      !
      call update_boundaries()
      !
   end subroutine update_boundary_conditions
!
!subroutine update_upwind_neigbours_wind()
!   !
!   use snapwave_data
!   use snapwave_domain, only: find_upwind_neighbours_1dir
!   !
!   implicit none
!   !
!   real*4, dimension(ntheta360) :: windspread360k
!   integer                      :: itheta, k, count
!   !
!   write(*,*)'Update upwind neighbours wind'
!   !
!   ! Find the upwind neigbours in each cell for wind direction
!   !
!   call find_upwind_neighbours_1dir(x,y,no_nodes,sferic,kp,np, u10dir, wu10, prevu10, dsu10)
!   !
!   ! approximate grid resolution to closed upwind boundary with half of the ds360 average
!   !
!   do k = 1, no_nodes
!       if (dsu10(k) == 0.0) then
!          !
!          count = 0
!          do itheta = 1, ntheta360
!              !
!              if (ds360(itheta, k) > 0.0) then
!                  count = count + 1
!              endif
!              !
!          enddo
!          !
!          dsu10(k) = sum(ds360(:, k)) / count / 2.0
!          !
!       endif
!   enddo
!   !
!   ! Update the distribution array of wind input
!   !
!   do k = 1, no_nodes
!     windspread360k = (cos(theta360-u10dir(k)))**2.0
!     where(cos(theta360-u10dir(k))<0.0) windspread360k = 0.0
!     windspread360k = (windspread360k/sum(windspread360k))/dtheta ! normalized and converted to input per rad
!     windspread360(:,k) = windspread360k
!   enddo
!   !
!end subroutine update_upwind_neigbours_wind
!
   subroutine update_boundary_points(t)
      !
      ! Update boundary conditions at boundary points
      !
      use snapwave_data
      !
      implicit none
      !
      real*8, intent(in) :: t
      !
      integer ib, itb
      !
      real*4 :: tbfac
      real*4 :: hs, tps, wd, dsp, zst
      !
      ! Interpolate boundary conditions in timeseries to boundary points
      !
      if (ntwbnd == 1) then
         !
         ! Just one record (stationary)
         !
         hst_bwv = hs_bwv(:, 1)
         tpt_bwv = tp_bwv(:, 1)
         wdt_bwv = wd_bwv(:, 1)
         dst_bwv = ds_bwv(:, 1)
         zst_bwv = zs_bwv(:, 1)
         !
      end if
      !
      do itb = itwbndlast, ntwbnd ! Loop in time
         !
         if (t_bwv(itb) > t .or. itb == ntwbnd) then
            !
            ! hold first / last values outside the time series instead of extrapolating
            tbfac = (t - t_bwv(itb - 1)) / (t_bwv(itb) - t_bwv(itb - 1))
            tbfac = min(max(tbfac, 0.0), 1.0)
            !
            do ib = 1, nwbnd ! Loop along boundary points
               !
               hs = hs_bwv(ib, itb - 1) + (hs_bwv(ib, itb) - hs_bwv(ib, itb - 1)) * tbfac
               tps = tp_bwv(ib, itb - 1) + (tp_bwv(ib, itb) - tp_bwv(ib, itb - 1)) * tbfac
               dsp = ds_bwv(ib, itb - 1) + (ds_bwv(ib, itb) - ds_bwv(ib, itb - 1)) * tbfac !dirspr
               zst = zs_bwv(ib, itb - 1) + (zs_bwv(ib, itb) - zs_bwv(ib, itb - 1)) * tbfac
               !
               call weighted_average(wd_bwv(ib, itb - 1), wd_bwv(ib, itb), 1.0 - tbfac, 2, wd) !wavdir
               !
               hst_bwv(ib) = hs
               tpt_bwv(ib) = tps
               wdt_bwv(ib) = wd
               dst_bwv(ib) = dsp
               zst_bwv(ib) = zst
               !
            end do
            !
            itwbndlast = itb
            exit
            !
         end if
      end do
      !
      ! Now generate wave spectra at the boundary points
      !
      ! Average wave period and direction to determine theta grid
      !
      if (ntwbnd > 0) then
         tpmean_bwv = sum(tpt_bwv) / size(tpt_bwv)
         zsmean_bwv = sum(zst_bwv) / size(zst_bwv)
         depth = max(zsmean_bwv - zb, hmin)
         wdmean_bwv = atan2(sum(sin(wdt_bwv) * hst_bwv) / sum(hst_bwv), sum(cos(wdt_bwv) * hst_bwv) / sum(hst_bwv))
      else
         depth = max(zsini - zb, hmin)
      end if
      !
   end subroutine update_boundary_points
!
   subroutine update_wind_field(t)
      !
      ! Update wind field at all grid cells
      !
      use snapwave_data
      !
      implicit none
      !
      real*8, intent(in) :: t
      !
      integer itb, k
      real*4, dimension(:), allocatable :: windspread360k
      !
      real*4 :: tbfac
      real*4 :: u10k, u10dirk
      !
      allocate (windspread360k(ntheta360))
      windspread360k = 0.0
      if (verbose == 1) call writelog('s', 'Update wind field ...')
      !
      ! Interpolate boundary conditions in timeseries to boundary points
      !
      if (ntu10bnd == 1) then
         !
         ! Just one
         !
         do k = 1, no_nodes
            u10(k) = u10_bwv(1, k)
            u10dir(k) = u10dir_bwv(1, k)
         end do
         !
      else

         do itb = itwindbndlast, ntu10bnd ! Loop in time
            !
            if (t_u10_bwv(itb) >= t .or. itb == ntu10bnd) then
               !
               tbfac = (t - t_u10_bwv(itb - 1)) / (t_u10_bwv(itb) - t_u10_bwv(itb - 1))
               tbfac = min(max(tbfac, 0.0), 1.0)
               !
               do k = 1, no_nodes ! Loop along boundary points
                  !
                  u10k = u10_bwv(itb - 1, k) + (u10_bwv(itb, k) - u10_bwv(itb - 1, k)) * tbfac
                  !
                  call weighted_average(u10dir_bwv(itb - 1, k), u10dir_bwv(itb, k), 1.0 - tbfac, 2, u10dirk)
                  !
                  u10(k) = u10k
                  u10dir(k) = u10dirk
                  !
               end do
               !
               itwindbndlast = itb
               exit
               !
            end if
            !
         end do
         !
      end if
      ! average wind direction
      !
      u10dmean = atan2(sum(sin(u10dir) * u10), sum(cos(u10dir) * u10))
      !
      ! Initialize the distribution array of wind input
      !
      do k = 1, no_nodes
         windspread360k = (cos(theta360 - u10dir(k)))**2.0
         where (cos(theta360 - u10dir(k)) < 0.0) windspread360k = 0.0
         windspread360k = (windspread360k / sum(windspread360k)) / dtheta ! normalized and converted to input per rad
         windspread360(:, k) = windspread360k
      end do
      !
   end subroutine update_wind_field
!
   subroutine make_theta_grid(central_theta)
      !
      ! make theta grid based on boundary mean wave direction
      !
      use snapwave_data
      !
      implicit none
      !
      real, intent(in) :: central_theta
      integer k, itheta, ind
      !
      ! Determine theta grid and adjust w, prev and ds tables
      !
      ! Definition of directional grid
      !
      ind = nint(central_theta / dtheta) - ntheta / 2; 
      do itheta = 1, ntheta
         i360(itheta) = mod2(itheta + ind, ntheta360)
      end do
      !
      do itheta = 1, ntheta
         !
         theta(itheta) = theta360(i360(itheta))
         !
         do k = 1, no_nodes
            w(1, itheta, k) = w360(1, i360(itheta), k)
            w(2, itheta, k) = w360(2, i360(itheta), k)
            prev(1, itheta, k) = prev360(1, i360(itheta), k)
            prev(2, itheta, k) = prev360(2, i360(itheta), k)
            ds(itheta, k) = ds360(i360(itheta), k)
            !
            windspreadfac(itheta, k) = windspread360(i360(itheta), k)
         end do
         !
      end do
      !
      if (wind == 1) then
         !
         ! initialization of distribution array of wind input
         !
         do k = 1, no_nodes
            windspreadfac(:, k) = (cos(theta - u10dir(k)))**mwind
            where (cos(theta - u10dir(k)) < 0.0) windspreadfac(:, k) = 0.0
            if (sum(windspreadfac(:, k)) > 0.0) then
               windspreadfac(:, k) = (windspreadfac(:, k) / sum(windspreadfac(:, k))) / dtheta
            else
               windspreadfac(:, k) = 0.0
            end if
         end do
         !
      end if
      !
   end subroutine make_theta_grid
!
   subroutine build_boundary_support_points_spectra()
      !
      ! Update directional spectra on boundary points from time series
      !
      use snapwave_data
      !
      implicit none
      !
      integer :: ib
      !
      real*4 :: E0, ms
      !
      do ib = 1, nwbnd ! Loop along boundary points
         E0 = 0.0625 * rho * g * hst_bwv(ib)**2
         ms = 1.0 / dst_bwv(ib)**2 - 1.0
         ! centred on the point's own direction (not the mean of all boundary points, wdmean_bwv), so that
         ! boundaries with different directions along them (e.g. around an island) are forced correctly
         dist = sign(1.0, cos(theta - wdt_bwv(ib))) * abs(cos(theta - wdt_bwv(ib)))**ms
         where (abs(mod(pi + theta - wdt_bwv(ib), 2.0 * pi) - pi) > 0.999 * pi / 2.0) dist = 0.0
         eet_bwv(:, ib) = dist / sum(dist) * E0 / dtheta
      end do
      !
   end subroutine build_boundary_support_points_spectra
!
   subroutine update_boundaries()
      !
      ! Update values at boundary points
      !
      use snapwave_data
      !
      implicit none
      !
      integer ib, i, k
      !
      ! Set wave parameters in all boundary points on grid
      !
      ! Loop through grid boundary points
      ! Now for all grid boundary points do spatial interpolation of the wave spectra from boundary points at polygon
      !
      ! No wave boundary conditions given (e.g. wind only): boundary points keep zero energy
      !
      if (nwbnd == 0) return
      !
      if (writetestfiles) open (113, file='testbnd.txt')
      do ib = 1, nb
         !
         k = nmindbnd(ib)
         !
         do i = 1, ntheta
            !
            ee(i, k) = eet_bwv(i, ind1_bwv_cst(ib)) * fac_bwv_cst(ib) + eet_bwv(i, ind2_bwv_cst(ib)) * (1.0 - fac_bwv_cst(ib))
            !
         end do
         !
         if (wind /= 1) then
            Tp(k) = tpmean_bwv
         else
            Tp(k) = Tpt_bwv(ind1_bwv_cst(ib)) * fac_bwv_cst(ib) + Tpt_bwv(ind2_bwv_cst(ib)) * (1.0 - fac_bwv_cst(ib))
         end if
         !
         if (writetestfiles) write (113, *) ib, k, (ee(i, k), i=1, ntheta)
      end do
      if (writetestfiles) close (113)
      !
      ! Update initial wave period to average bwv if not specified in .inp
      !
      if (wind /= 1) then
         Tpini = tpmean_bwv
      end if
      !
   end subroutine update_boundaries
!
   subroutine read_wind_data()
      !
      use snapwave_data
      use snapwave_domain, only: read_interpolate_map_input
      !
      implicit none
      !
      real*4 :: u10_0, u10dir_0
      integer :: it, k
      logical :: fileu10_exists, fileu10dir_exists
      !
      if (windlistfile /= '') then
         !
         ! Read data from windlistfile: timeseries of spatially uniform / varying winds
         !
         call read_wind_data_from_list()
         !
      else
         !
         ! only one wind boundary condition given, read from .inp
         !
         ntu10bnd = 1
         !
         allocate (t_u10_bwv(ntu10bnd))
         allocate (u10_bwv(ntu10bnd, no_nodes))
         allocate (u10dir_bwv(ntu10bnd, no_nodes))

         inquire (file=trim(u10str), exist=fileu10_exists)
         inquire (file=trim(u10dirstr), exist=fileu10dir_exists)
         !
         if (fileu10_exists) then
            !
            call read_interpolate_map_input(u10str, no_nodes, x, y, sferic, u10_bwv(1, :))
            !
         else
            !
            call writelog('ls', '   Magnitude of u10 has uniform value of '//trim(u10str))
            read (u10str, *) u10_0
            u10_bwv(1, :) = u10_0
            !
         end if
         !
         if (fileu10dir_exists) then
            !
            call read_interpolate_map_input(u10dirstr, no_nodes, x, y, sferic, u10dir_bwv(1, :))
            !
         else
            !
            call writelog('ls', '   Direction of u10 has uniform value of '//trim(u10dirstr))
            read (u10dirstr, *) u10dir_0
            u10dir_bwv(1, :) = u10dir_0
            !
         end if
         !
         do it = 1, ntu10bnd
            do k = 1, no_nodes
               u10dir_bwv(it, k) = mod(270.0 - u10dir_bwv(it, k), 360.0) * (4.0 * atan(1.0)) / 180.0 ! from nautical coming from in degrees to cartesian going to in radians
            end do
         end do
         !
      end if

   end subroutine read_wind_data
!
   subroutine read_wind_data_from_list()
      !
      use snapwave_data
      use snapwave_domain, only: read_interpolate_map_input
      !
      implicit none
      !
      integer :: irec
      integer :: ier
      integer :: it
      real*4 :: dum
      real*4 :: u10dir_0, u10_0
      character*256 :: u10str_it, u10dirstr_it
      logical :: fileu10_exists, fileu10dir_exists
      !
      call writelog('ls', 'Reading windlist file '//trim(windlistfile)//' ...')
      !
      ! Find out how many consecutive wind fields are given
      !
      open (11, file=windlistfile)
      irec = 0
      ier = 0
      do while (ier == 0)
         read (11, *, iostat=ier) dum
         irec = irec + 1
      end do
      !
      ntu10bnd = irec - 1
      !
      allocate (t_u10_bwv(ntu10bnd))
      allocate (u10_bwv(ntu10bnd, no_nodes))
      allocate (u10dir_bwv(ntu10bnd, no_nodes))
      !
      ! Read all timestamps line by line
      !
      rewind (11)
      do it = 1, ntu10bnd
         !
         !read(11,*)t_u10_bwv(it),u10str_it,u10dirstr_it
         read (11, *) t_u10_bwv(it), u10str_it, u10dirstr_it
         !
         inquire (file=trim(u10str_it), exist=fileu10_exists)
         inquire (file=trim(u10dirstr_it), exist=fileu10dir_exists)
         !
         ! read wind magnitude
         !
         if (fileu10_exists) then
            !
            call read_interpolate_map_input(u10str_it, no_nodes, x, y, sferic, u10_bwv(it, :))
            !
         else
            !
            ! convert read value to double, and assign uniformly to grid
            !
            read (u10str_it, *) u10_0
            u10_bwv(it, :) = u10_0
            !
         end if
         !
         ! read wind direction
         !
         if (fileu10dir_exists) then
            !
            call read_interpolate_map_input(u10dirstr_it, no_nodes, x, y, sferic, u10dir_bwv(it, :))
            !
         else
            !
            ! convert read value to double, and assign uniformly to grid
            !
            read (u10dirstr_it, *) u10dir_0
            u10dir_bwv(it, :) = u10dir_0
            !
         end if
         !
      end do
      !
      close (11)
      !
      u10dir_bwv = mod(270.0 - u10dir_bwv, 360.0) * deg2rad ! from nautical coming from in degrees to cartesian going to in radians
      !
   end subroutine read_wind_data_from_list
!
!subroutine read_wind_field()
!   !
!   use snapwave_data
!   use snapwave_domain, only: read_interpolate_map_input, find_upwind_neighbours_1dir
!   !
!   implicit none
!   !
!   real*4, dimension(ntheta360) :: windspread360k
!   real*4                       :: u10_0, u10dir_0
!   integer                      :: file_exists, k, itheta, count
!
!   !
!   ! Spatially-uniform/varying wind field magnitude
!   !
!   inquire(file=trim(u10str), exist=file_exists)
!   if (file_exists) then
!       call read_interpolate_map_input(u10str,no_nodes, x, y, sferic, u10)
!   else
!       ! convert read value to double, and assign uniformly to grid
!       write(*,*)'u10 has uniform value of ', trim(u10str)
!       read( u10str, '(f10.4)' )  u10_0
!       u10=u10_0
!   endif
!   !
!   ! Spatially-uniform/varying wind field direction
!   !
!   inquire(file=trim(u10dirstr), exist=file_exists)
!   if (file_exists) then
!       call read_interpolate_map_input(u10dirstr,no_nodes, x, y, sferic, u10dir)
!   else
!       ! convert read value to double, and assign uniformly to grid
!       write(*,*)'u10dir has uniform value of ', trim(u10dirstr)
!       read(u10dirstr, '(f10.4)' )  u10dir_0
!       u10dir=u10dir_0
!   endif
!   u10dir=mod(270.0-u10dir, 360.0)*(4.0*atan(1.0))/180.0 ! from nautical coming from in degrees to cartesian going to in radians
!   !
!   ! average wind direction
!   !
!   u10dmean = atan2(sum(sin(u10dir)*u10)/sum(u10),sum(cos(u10dir)*u10)/sum(u10))
!   !
!   ! Initialize the distribution array of wind input
!   !
!   do k = 1,no_nodes
!      windspread360k = (cos(theta360-u10dir(k)))**2.0
!      where(cos(theta360-u10dir(k))<0.0) windspread360k = 0.0
!      windspread360k = (windspread360k/sum(windspread360k))/dtheta ! normalized and converted to input per rad
!      windspread360(:,k) = windspread360k
!   enddo
!   !
!   ! Find the upwind neigbours in each cell for wind direction
!   !
!   call find_upwind_neighbours_1dir(x, y, no_nodes, sferic, kp, np, u10dir, wu10,prevu10, dsu10)
!   !
!   ! approximate grid resolution to closed upwind boundary with half of the ds360 average
!   !
!   do k = 1, no_nodes
!       if (dsu10(k) == 0.0) then
!          !
!          count = 0
!          do itheta = 1, ntheta360
!              !
!              if (ds360(itheta, k) > 0.0) then
!                  count = count + 1
!              endif
!              !
!          enddo
!          !
!          dsu10(k) = sum(ds360(:, k)) / count / 2
!          !
!       endif
!   enddo
!   !
!end subroutine read_wind_field
!
   subroutine weighted_average(val1, val2, fac, iopt, val3) ! as in sfincs_boundaries.f90
      !
      implicit none
      !
      integer, intent(in) :: iopt
      real*4, intent(in) :: val1
      real*4, intent(in) :: val2
      real*4, intent(in) :: fac
      real*4, intent(out) :: val3
      !
      real*4 :: u1
      real*4 :: v1
      real*4 :: u2
      real*4 :: v2
      real*4 :: u
      real*4 :: v
      !
      if (iopt == 1) then
         !
         ! Regular
         !
         val3 = val1 * fac + val2 * (1.0 - fac)
         !
      else
         !
         ! Angles (input must be in radians!)
         !
         u1 = cos(val1)
         v1 = sin(val1)
         u2 = cos(val2)
         v2 = sin(val2)
         !
         u = u1 * fac + u2 * (1.0 - fac)
         v = v1 * fac + v2 * (1.0 - fac)
         !
         val3 = atan2(v, u)
         !
      end if
      !
   end subroutine weighted_average
!
   function mod2(a, b) result(c)
      integer a, b, c
      !
      c = mod(a, b)
      if (c == 0) c = b
      if (c < 0) c = c + b

   end function
!
!
!
end module
