      module b2mod_input_fields
      use b2mod_types
      use b2mod_constants
      use b2us_plasma
      use b2mod_b2cmpa
      implicit none
      external find_file, xerrab

      contains

*-----------------------------------------------------------------------

      subroutine transport_input_fields(nCv, ns, pl, rt, dv,
     & partial_allowed, idna, idpa, ivla, ivma, ivsa,
     & ihci, ihvi, ihce, ihve, isig, ialf)
      implicit none
************************************************************************
*     Subroutine for reading 2D (nCv) transport coefficients fields
*     provided by an external source, such as GENE-X.
*     IMPORTANT: Partial assignment is allowed when switch=2.
*     IPAR: 2026-08
*     Inputfile: b2.transport.fields
*     - Assign a nCv TP field to species is: <TC name>(is) = ... (nCv)
*     - Assign a given TP field to other species is:
*       <TC name>_ns(species) = is of wanted species TP
*         e.g. hci_ns(2:6) = 1 to assign hci of is=1 to is=2,...,6
*         e.g. vla_ns(0, 2:6) = 1 to assign vla(0) of 1 to 2,...,6
*
*    List of implemented transport coefficients (from b2tqna.F):
*    - dna: particle transport coefficients for grad(na).
*    - dpa: particle transport coefficients for grad(pa).
*    - vla: anomalous velocity.
*    - vma: anomalous velocity in parallel momentum balance equation.
*    - vsa: viscosity.
*    - hci: atom thermal conductivity.
*    - hvi: atom thermal strange velocity.
*    - hce: electron thermal conductivity.
*    - hve: electron thermal strange velocity.
*    - sig: electrical conductivity.
*    - alf: thermo-electric coefficient.
*
*    Particle transport.
*      fnax(is) =
*        -dna(is)*(d/dx)na(is)
*        -dpa(is)*(d/dx)pa(is)
*        +vla(0)*na(is)
*      fnay(is) =
*        -dna(is)*(d/dy)na(is)
*        -dpa(is)*(d/dy)pa(is)
*        +vla(1)*na(is)
*
*    Parallel momentum transport.
*      momx(is) = vma(0,is)*na(is)*up(is) - vsa(is)*(d/dx)up(is)
*      momy(is) = vma(1,is)*na(is)*up(is) - vsa(is)*(d/dy)up(is)
*
*    Atom heat flux.
*      fhix = -sum(hci)*(d/dx)ti + sum(hvi)*na*ti
*      fhiy = -sum(hci)*(d/dy)ti + sum(hvi)*na*ti
*
*    Electron heat flux.
*      fhex = alf*te*ehx - hce*(d/dx)te + hve*ne*te
*      fhey = alf*te*ehy - hce*(d/dy)te + hve*ne*te
*
*    Electric current.
*      fchx = sig*ehx - alf*(d/dx)te
*      fchy = sig*ehy - alf*(d/dy)te
*
*    Here, ehx and ehy are the components of the modified electric
*    field:
*    ehx = -(d/dx)po + (1/(qe*ne))*(d/dx)(ne*te),
*    ehy = -(d/dy)po + (1/(ne*te))*(d/dy)(ne*te).
*
************************************************************************

*.....Input arguments (unchanged on exit)
      integer, intent(in) :: nCv, ns
      type (B2Plasma), intent (in) :: pl
      type (B2Derivatives), intent (in) :: dv
      type (B2Rates), intent (in) :: rt
      logical :: partial_allowed

*.....Input-output arguments (possibly changed on exit)
      real(kind=R8), intent(inout) :: idna(nCv, 0:ns-1)
      real(kind=R8), intent(inout) :: idpa(nCv, 0:ns-1)
      real(kind=R8), intent(inout) :: ivla(nCv, 0:1, 0:ns-1)
      real(kind=R8), intent(inout) :: ivma(nCv, 0:1, 0:ns-1)
      real(kind=R8), intent(inout) :: ivsa(nCv, 0:ns-1)
      real(kind=R8), intent(inout) :: ihci(nCv, 0:ns-1)
      real(kind=R8), intent(inout) :: ihvi(nCv, 0:1)
      real(kind=R8), intent(inout) :: ihce(nCv)
      real(kind=R8), intent(inout) :: ihve(nCv, 0:1)
      real(kind=R8), intent(inout) :: isig(nCv)
      real(kind=R8), intent(inout) :: ialf(nCv)

*.....Internal variables
      integer :: is
      character(len=256) :: filename
      logical :: file_ok
      real(kind=R8), parameter :: nml_unset = -huge(1.0_R8)
      real(kind=R8) :: dna(nCv, 0:ns-1)
      real(kind=R8) :: dpa(nCv, 0:ns-1)
      real(kind=R8) :: vla(nCv, 0:1, 0:ns-1)
      real(kind=R8) :: vma(nCv, 0:1, 0:ns-1)
      real(kind=R8) :: vsa(nCv, 0:ns-1)
      real(kind=R8) :: hci(nCv, 0:ns-1)
      real(kind=R8) :: hvi(nCv, 0:1)
      real(kind=R8) :: hce(nCv)
      real(kind=R8) :: hve(nCv, 0:1)
      real(kind=R8) :: sig(nCv)
      real(kind=R8) :: alf(nCv)
      logical :: new_dna(nCv, 0:ns-1)
      logical :: new_dpa(nCv, 0:ns-1)
      logical :: new_vla(nCv, 0:1, 0:ns-1)
      logical :: new_vma(nCv, 0:1, 0:ns-1)
      logical :: new_vsa(nCv, 0:ns-1)
      logical :: new_hci(nCv, 0:ns-1)
      logical :: new_hvi(nCv, 0:1)
      logical :: new_hce(nCv)
      logical :: new_hve(nCv, 0:1)
      logical :: new_sig(nCv)
      logical :: new_alf(nCv)
      integer :: dna_ns(0:ns-1)
      integer :: dpa_ns(0:ns-1)
      integer :: vla_ns(0:1, 0:ns-1)
      integer :: vma_ns(0:1, 0:ns-1)
      integer :: vsa_ns(0:ns-1)
      integer :: hci_ns(0:ns-1)
      namelist /transport/
     &  dna, dpa, vla, vma, vsa, hci, hvi, hce, hve, sig, alf,
     &  dna_ns, dpa_ns, vla_ns, vma_ns, vsa_ns, hci_ns

*.....Initialization
      filename = 'b2.transport.fields'
      dna = nml_unset
      dpa = nml_unset
      vla = nml_unset
      vma = nml_unset
      vsa = nml_unset
      hci = nml_unset
      hvi = nml_unset
      hce = nml_unset
      hve = nml_unset
      sig = nml_unset
      alf = nml_unset
      dna_ns = -1
      dpa_ns = -1
      vla_ns = -1
      vma_ns = -1
      vsa_ns = -1
      hci_ns = -1


*.....Find b2.transport.fields and gather the provided namelist values
      call find_file(filename, file_ok)
      if (file_ok) then
        open(99, file=filename)
        write(*,*) 'Reading transport fields namelist from ',
     &    trim(filename)
#ifdef USE_MPI
        read(99, transport, err=999)
#else
        read(99, transport)
#endif
        write(*,*) 'Read transport fields namelist from ',
     &    trim(filename)
        close(99)
      else
        call xerrab (' No '//trim(filename))
      endif


*.....Find which values were set by the namelist
      new_dna = (dna .ne. nml_unset)
      new_dpa = (dpa .ne. nml_unset)
      new_vla = (vla .ne. nml_unset)
      new_vma = (vma .ne. nml_unset)
      new_vsa = (vsa .ne. nml_unset)
      new_hci = (hci .ne. nml_unset)
      new_hvi = (hvi .ne. nml_unset)
      new_hce = (hce .ne. nml_unset)
      new_hve = (hve .ne. nml_unset)
      new_sig = (sig .ne. nml_unset)
      new_alf = (alf .ne. nml_unset)


*.....Accept or reject partial nCv fields and update allowed entries
      write(*,*) "Allowed partial assignmed of fields? ",partial_allowed
      if (.not. partial_allowed) then
        do is=0,ns-1
          if (.not. all(new_dna(:,is))) new_dna(:,is)=.false.
          if (.not. all(new_dpa(:,is))) new_dpa(:,is)=.false.
          if (.not. all(new_vla(:,0,is))) new_vla(:,0,is)=.false.
          if (.not. all(new_vla(:,1,is))) new_vla(:,1,is)=.false.
          if (.not. all(new_vma(:,0,is))) new_vma(:,0,is)=.false.
          if (.not. all(new_vma(:,1,is))) new_vma(:,1,is)=.false.
          if (.not. all(new_vsa(:,is))) new_vsa(:,is)=.false.
          if (.not. all(new_hci(:,is))) new_hci(:,is)=.false.
        enddo
        if (.not. all(new_hvi(:,0))) new_hvi(:,0)=.false.
        if (.not. all(new_hvi(:,1))) new_hvi(:,1)=.false.
        if (.not. all(new_hce)) new_hce=.false.
        if (.not. all(new_hve(:,0))) new_hve(:,0)=.false.
        if (.not. all(new_hve(:,1))) new_hve(:,1)=.false.
        if (.not. all(new_sig)) new_sig=.false.
        if (.not. all(new_alf)) new_alf=.false.
      endif


*.....Were any valid values provided?
      do is=0,ns-1
        if (any(new_dna(:,is))) write(*,*) 'DNA field for is=', is
        if (any(new_dpa(:,is))) write(*,*) 'DPA field for is=', is
        if (any(new_vla(:,0,is))) write(*,*) 'VLA(0) field, for is=', is
        if (any(new_vla(:,1,is))) write(*,*) 'VLA(1) field, for is=', is
        if (any(new_vma(:,0,is))) write(*,*) 'VMA(0) field, for is=', is
        if (any(new_vma(:,1,is))) write(*,*) 'VMA(1) field, for is=', is
        if (any(new_vsa(:,is))) write(*,*) 'VSA field, for is=', is
        if (any(new_hci(:,is))) write(*,*) 'HCI field, for is=', is
      enddo
      if (any(new_hvi(:,0))) write(*,*) 'HVI(0) field'
      if (any(new_hvi(:,1))) write(*,*) 'HVI(1) field'
      if (any(new_hce)) write(*,*) 'HCE field'
      if (any(new_hve(:,0))) write(*,*) 'HVE(0) field'
      if (any(new_hve(:,1))) write(*,*) 'HVE(1) field'
      if (any(new_sig)) write(*,*) 'SIG field'
      if (any(new_alf)) write(*,*) 'ALF field'


*.....Where fields are not new, preserve the value on entry
      where (.not. new_dna) dna = idna
      where (.not. new_dpa) dpa = idpa
      where (.not. new_vla) vla = ivla
      where (.not. new_vma) vma = ivma
      where (.not. new_vsa) vsa = ivsa
      where (.not. new_hci) hci = ihci
      where (.not. new_hvi) hvi = ihvi
      where (.not. new_hce) hce = ihce
      where (.not. new_hve) hve = ihve
      where (.not. new_sig) sig = isig
      where (.not. new_alf) alf = ialf


*.....Assign fields from species to target species, but only if
*     the target species field was provided in the namelist
      do is=0,ns-1

        if (dna_ns(is).gt.-1) then
          if (any(new_dna(:,dna_ns(is)))) then
            where (new_dna(:,dna_ns(is)))
              dna(:,is)=dna(:,dna_ns(is))
            endwhere
            write(*,*) 'DNA field of species', is,
     &        'was set that of species', dna_ns(is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set DNA field of species ', is,
     &        ' to the UNASSIGNED field of species ', dna_ns(is)
          endif
        endif

        if (dpa_ns(is).gt.-1) then
          if (any(new_dpa(:,dpa_ns(is)))) then
            where (new_dpa(:,dpa_ns(is)))
              dpa(:,is)=dpa(:,dpa_ns(is))
            endwhere
            write(*,*) 'DPA field of species', is,
     &        'was set that of species', dpa_ns(is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set DPA field of species ', is,
     &        ' to the UNASSIGNED field of species ', dpa_ns(is)
          endif
        endif

        if (vla_ns(0,is).gt.-1) then
          if (any(new_vla(:,0,vla_ns(0,is)))) then
            where (new_vla(:,0,vla_ns(0,is)))
              vla(:,0,is)=vla(:,0,vla_ns(0,is))
            endwhere
            write(*,*) 'VLA(0) field of species', is,
     &        'was set that of species', vla_ns(0,is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set VLA(0) field of species ', is,
     &        ' to the UNASSIGNED field of species ', vla_ns(0,is)
          endif
        endif

        if (vla_ns(1,is).gt.-1) then
          if (any(new_vla(:,1,vla_ns(1,is)))) then
            where (new_vla(:,1,vla_ns(1,is)))
              vla(:,1,is)=vla(:,1,vla_ns(1,is))
            endwhere
            write(*,*) 'VLA(1) field of species', is,
     &        'was set that of species', vla_ns(1,is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set VLA(1) field of species ', is,
     &        ' to the UNASSIGNED field of species ', vla_ns(1,is)
          endif
        endif

        if (vma_ns(0,is).gt.-1) then
          if (any(new_vma(:,0,vma_ns(0,is)))) then
            where (new_vma(:,0,vma_ns(0,is)))
              vma(:,0,is)=vma(:,0,vma_ns(0,is))
            endwhere
            write(*,*) 'VMA(0) field of species', is,
     &        'was set that of species', vma_ns(0,is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set VMA(0) field of species ', is,
     &        ' to the UNASSIGNED field of species ', vma_ns(0,is)
          endif
        endif

        if (vma_ns(1,is).gt.-1) then
          if (any(new_vma(:,1,vma_ns(1,is)))) then
            where (new_vma(:,1,vma_ns(1,is)))
              vma(:,1,is)=vma(:,1,vma_ns(1,is))
            endwhere
            write(*,*) 'VMA(1) field of species', is,
     &        'was set that of species', vma_ns(1,is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set VMA(1) field of species ', is,
     &        ' to the UNASSIGNED field of species ', vma_ns(1,is)
          endif
        endif

        if (vsa_ns(is).gt.-1) then
          if (any(new_vsa(:,vsa_ns(is)))) then
            where (new_vsa(:,vsa_ns(is)))
              vsa(:,is)=vsa(:,vsa_ns(is))
            endwhere
            write(*,*) 'VSA field of species', is,
     &        'was set that of species', vsa_ns(is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set VSA field of species ', is,
     &        ' to the UNASSIGNED field of species ', vsa_ns(is)
          endif
        endif

        if (hci_ns(is).gt.-1) then
          if (any(new_hci(:,hci_ns(is)))) then
            where (new_hci(:,hci_ns(is)))
              hci(:,is)=hci(:,hci_ns(is))
            endwhere
            write(*,*) 'HCI field of species', is,
     &        'was set that of species', hci_ns(is)
          else
            write(*,'(A, A, I0, A, I0)') ' WARNING: ',
     &        'Denied request to set HCI field of species ', is,
     &        ' to the UNASSIGNED field of species ', hci_ns(is)
          endif
        endif

      enddo



*.....Calculate actual transport factors for coeffs that were changed
      !!IPAR: Not sure what to do about vma, hvi, and hve
      !dna, vla(0:1) remain unchanged
      !sig assigned so assummed normalized depending on csig_an_syle
      do is=0,ns-1
        where (new_dpa(:,is))
          dpa(:,is) = dpa(:,is)/(rt%rza(:,is)*pl%te*pl%ti)
        endwhere
        where(new_hci(:,is)) hci(:,is) = hci(:,is)*pl%na(:,is)
        where(new_vsa(:,is)) vsa(:,is) = vsa(:,is)*mp*am(is)*pl%na(:,is)
      enddo
      where(new_hce) hce = hce*dv%ne
      where(new_sig) sig = sig*qe*dv%ne
      where(new_alf) alf = alf*dv%ne*sqrt(qe/pl%te)

      return
#ifdef USE_MPI
  999 call xerrab ('ERROR while reading '//trim(filename)//'!')
#endif
      end subroutine transport_input_fields

      end module b2mod_input_fields
