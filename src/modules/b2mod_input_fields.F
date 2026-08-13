      module b2mod_input_fields
      use b2mod_types
      use b2mod_constants
      use b2us_plasma
      use b2mod_b2cmpa
      implicit none
      external find_file, xerrab

      contains

*-----------------------------------------------------------------------

      subroutine transport_input_fields(nCv, ns, pl, hci, vsa)
      implicit none
!**************************************************************************
!*     subroutine for reading in transport coefficients 2D fields         *
!*     provided by an external source, such as GENE-X.                    *
!*     IPAR: 2026-08                                                      *
!*     Inputfile: b2.transport.fields                                     *
!*     *_ns(species) = target TP                                          *
!*                                                                        *
!**************************************************************************

*   ..input arguments (unchanged on exit)
      integer, intent(in) :: nCv, ns
      type (B2Plasma), intent (in) :: pl

*   ..output arguments (unspecified on entry)
      real(kind=R8), intent(out) :: hci(nCv, 0:ns-1)
      real(kind=R8), intent(out) :: vsa(nCv, 0:ns-1)

*   ..internal variables
      integer :: is
      integer :: hci_ns(0:ns-1)
      integer :: vsa_ns(0:ns-1)
      character(len=256) :: filename
      logical :: file_ok
      namelist /transport/ hci, vsa,
     &  hci_ns, vsa_ns

*   ..initialization
      filename = 'b2.transport.fields'
      hci = -1
      vsa = -1
      hci_ns = -1
      vsa_ns = -1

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

#ifdef DBG
      write(*,*) 'Transport field namelist before re-assignment'
      write(*, transport)
#endif

*   ..Assign fields from species to target species
      do is=0,ns-1
        if (hci_ns(is).gt.-1) then
          hci(:,is)=hci(:,hci_ns(is))
          write(*,*) 'HCI field of species', is,
     &      'was set to HCI field of species', hci_ns(is)
        endif
        if (vsa_ns(is).gt.-1) then
          vsa(:,is)=vsa(:,vsa_ns(is))
          write(*,*) 'VSA field of species', is,
     &      'was set to VSA field of species', vsa_ns(is)
        endif
      enddo

#ifdef DBG
      write(*,*) 'Transport field namelist after re-assignment'
      write(*, transport)
#endif


*   ..calculate actual transport coefficients

      do is=0,ns-1
        hci(:,is) = hci(:,is)*pl%na(:,is)
        vsa(:,is) = vsa(:,is)*mp*am(is)*pl%na(:,is)
      enddo

!#ifdef DBG
      write(*,*) 'HCI field = ', hci
      write(*,*) 'VSA field = ', vsa
!#endif



      return

#ifdef USE_MPI
  999 call xerrab ('ERROR while reading '//trim(filename)//'!')
#endif

      end subroutine transport_input_fields






















      end module b2mod_input_fields
