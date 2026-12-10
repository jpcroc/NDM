module sitesconfig
   USE arret_ndm_mod,only:arret_ndm
  USE T_kind_param_m,only:double,long
  use gen_com_m,only:uwrt,lwrt,rang,lspacendm,zero,low_limit
  use cellconfig,only:cell_config
#ifdef PARA
  use mpi
  USE Tpara,only:NDM_MPI_REAL_DOUBLE,ierr,mpi_communicator,endmpi,nprocspace
use newunit_mod,only:newunit
 USE atomconfig,only : atom_config
 use boxconfig,only:box_config
 
#endif
  use paraconfig,only:para_config
  use Tpara,only:mpi_communicator,endmpi
  USE var_pot,only:ntyp
  USE notperiod_mod,only: notperiod
  use align_ref_mod
  USE cryst_to_cart_mod, ONLY: cryst_to_cart
     
  implicit none
#ifdef PARA
  integer,dimension(MPI_STATUS_SIZE):: status  ! statut de la communication
#endif
  integer,parameter::maxocc=4
  integer::iteshiftcorr,itesiteswrite
  integer::unitsitetrack ! pour la sortie des évolutions de site
  logical::lbss(20),ltypesite(20)

  type sites_config ! type minimal des configurations atomiques. Tous les composants seront toujours alloué (im_glob seulement si PARA)
     integer::ims=0,ims_glob ! im nb de sites sur le proc, taille des tableaux sur le proc, im_glob nombre d'atomes en tout,imm_glob, taille des tableaux complets
     real(double),allocatable:: xps(:,:) ! positions des sites (3,ims) en coordonnées REDUITES
!     real(double),allocatable:: vSat(:,:) ! vecteur joignant le site à son atome (n'a de sens que quand il y en a 1 seul)
     real(double):: shiftm(3) ! moyennes des vecteurs joignant le site l'atome qui l'occupe !(3)
     integer,allocatable :: occ(:) !occupations des sites
     integer,allocatable :: iats(:,:) !indice des atomes dans le site (1:occ(i),i)
     integer,allocatable :: typats(:,:) ! types des atomes du site (1:occ(i),i)
     integer,allocatable :: typsite(:) ! types du site (i)
     
     integer,allocatable :: occor(:) !occupations des sites
     integer,allocatable :: iatsor(:,:) !indice des atomes dans le site (1:occ(i),i)
     integer,allocatable :: typatsor(:,:) ! types des atomes du site (1:occ(i),i)
     integer,allocatable :: typsiteor(:) ! types du site (i)
     
     integer,allocatable :: occcur(:) !occupations des sites
     integer,allocatable :: iatscur(:,:) !indice des atomes dans le site (1:occ(i),i)
     integer,allocatable :: typatscur(:,:) ! types des atomes du site (1:occ(i),i)
     integer,allocatable :: typsitecur(:) ! types du site (i)
     logical,allocatable ::lgul(:)
     
     integer,allocatable ::indchange(:)
     integer::nchange
     integer,allocatable::ielat(:)
     
   contains
     procedure, pass::build_from_atconf
     procedure, pass::build_from_gin
     procedure, pass::writegin
     procedure, pass::fillandcheck
     procedure, pass::print
     procedure, private::alloc


  end type sites_config

  type(sites_config)::sites0,sitesref
    logical::lusesites
contains
  !initialisations
  subroutine print(sites,unit)
    class(sites_config),intent(in)::sites
    integer,optional::unit
    integer::unitw,is,ims,iocc,j
    unitw=uwrt
    if (present(unit))unitw=unit
    write(unitw,*)'nb de sites ',sites%ims
    ims=sites%ims
    do is=1,ims
       write(uwrt,*)
       write(unitw,*)'SITE ',is
       write(unitw,*)'XPS ',is,sites%xps(:,is)
       write(unitw,*)'OCC ',is,sites%occ(is)
       iocc=sites%occ(is)
       write(unitw,*)' IATS',is,(sites%iats(j,is),j=1,iocc)
       write(unitw,*)' typats',is,(sites%typats(j,is),j=1,iocc)
       write(unitw,*)' typesite',is,sites%typsite(is)
    end do
  end subroutine print
    
  subroutine build_from_atconf(sites, atcf,boxcf,occm,lts)
    class(atom_config),intent(in)::atcf
    class(box_config),intent(in)::boxcf
    integer,intent(in),optional ::occm
    logical,intent(in):: lts(:)
    class (sites_config)::sites
    real(double),allocatable::xpwork(:,:)
    integer::i,ic,ims,k,im,is

    im=atcf%im
    ims=count(lts(atcf%ityp(1:im)))
    allocate(xpwork(1:3,1:ims))
    do k = 1, 3
       xpwork(k,:) = pack(atcf%xp(k,1:im), lts(atcf%ityp(1:im)))
    end do
    call cryst_to_cart(ims, xpwork, boxcf%bg, -1)
    if (present(occm)) then 
       call alloc(sites,ims,occm)
    else
       call alloc(sites,ims)
    end if
    sites%occ(:)=1
    sites%occor(:)=1
    do i=1,ims
       sites%iatsor(1,i)=i
       sites%iats(1,i)=i
    end do
    sites%xps(:,1:ims)=xpwork(:,1:ims)
    sites%typats(1,1:ims)=pack(atcf%ityp(1:im),lts(atcf%ityp(1:im)))
    sites%typsite(1:ims)=sites%typats(1,1:ims)
    sites%typatsor(1,1:ims)=sites%typats(1,1:ims)
    sites%typatscur= sites%typatsor
    sites%typsiteor= sites%typsite
    sites%typsitecur= sites%typsite
    sites%iatscur= sites%iatsor
    sites%occcur= sites%occor
!    do is=1,ims
!       write(uwrt,*)'occ',is,sites%occ(is)
!    end do

  end subroutine build_from_atconf


  subroutine build_from_gin(sites, ginfile,occmr)
    character(len=*),intent(in) :: ginfile
    integer,intent(in),optional ::occmr
    class (sites_config)::sites
    integer::lat(3)
    real(double)::xpr(3)
    integer::occm
    integer::i,ic,ims,lugin,imr,i1,i2,i3,ir
    character(len=1000)  :: ligne
    integer :: il, ntl,nmots,typr(maxocc),typs
    
    call newunit(lugin)
    open(unit=lugin, file=ginfile, status='unknown')
    write(uwrt,*)'IN BFG'
    read (lugin, *) lat(1), lat(2), lat(3)
    read(lugin,*);    read(lugin,*);    read(lugin,*)
    read(lugin,*)imr
    ims=lat(1)*lat(2)*lat(3)*imr
!    allocate(xpwork(1:3,1:ims)
    occm=maxocc
    if (present(occmr))occm=occmr
    call alloc(sites,ims,occm)

    i=0
    do ir=1,imr
       read(lugin, '(a)') ligne
       ligne = ' ' // ligne
       nmots = count([(ligne(il:il) /= ' ' .and. ligne(il-1:il-1) == ' ', il = 2, len_trim(ligne))])
       ntl=nmots-4
       if (ntl.gt.occm) then
          write(uwrt,*)'trop d atomes dans ce site augmenter maxocc à la compilation'
          call arret_ndm
       end if
       read(ligne, *) xpr(1:3), typs,typr(1:ntl)
       do i1=1,lat(1)
          do i2=1,lat(2)
             do i3=1,lat(3)
                i=i+1
                sites%occ(i)=ntl
                sites%typsite(i)=typs
                sites%xps(1,i)=(float(i1-1)+xpr(1))/lat(1)
                sites%xps(2,i)=(float(i2-1)+xpr(2))/lat(2)
                sites%xps(3,i)=(float(i3-1)+xpr(3))/lat(3)
                sites%typats(1:ntl,i)=typr(1:ntl)
             end do
          end do
       end do
    end do
    sites%occor(:)=sites%occ(:)    
    sites%typatsor(:,1:ims)= sites%typats(:,1:ims)
    sites%typatscur= sites%typatsor
    sites%occcur= sites%occor
    close(lugin)
  end subroutine build_from_gin
  subroutine writegin(sites,boxcf,ginout)
    class(sites_config),intent(in)::sites
    class(box_config),intent(in):: boxcf
    character (len=*)::ginout
    integer::i,j,is,ic,ug
    real(double)::at(3,3)
    at(:,:)=1d8*boxcf%at(:,:)
    write(uwrt,*)'sites gin out ',ginout
    call newunit(ug)
    open(unit=ug,file=ginout)
    write(ug,*) '1 1 1'
    write (ug,'(3F15.9)')at(1,1),at(2,1),at(3,1)
    write (ug,'(3F15.9)')at(1,2),at(2,2),at(3,2)
    write (ug,'(3F15.9)')at(1,3),at(2,3),at(3,3)
    write(ug,*)sites%ims
    do is=1,sites%ims
       write(ug,*)sites%xps(:,is),sites%typsite(is),sites%typats(1:sites%occ(is), is)
    end do
    close(ug)
  end subroutine writegin

  subroutine alloc(sites,ims,occmr)
    integer,intent(in)::ims
    class (sites_config)::sites
    integer,optional::occmr
    integer::occm
    occm=maxocc
    if (present(occmr))occm=occmr
    
    sites%ims=ims
    allocate(sites%lgul(ims))
    allocate(sites%xps(3,ims))
!    allocate(sites%vSat(3,ims))

    allocate(sites%ielat(ims))
    
    allocate(sites%occ(ims))
    allocate(sites%occor(ims))
    allocate(sites%occcur(ims))
    
    allocate(sites%typsite(ims))
    allocate(sites%typsiteor(ims))
    allocate(sites%typsitecur(ims))
    
    allocate(sites%iats(occm,ims))
    allocate(sites%iatsor(occm,ims))
    allocate(sites%iatscur(occm,ims))
    
    allocate(sites%typats(occm,ims))
    allocate(sites%typatsor(occm,ims))
    allocate(sites%typatscur(occm,ims))
    sites%typats=0
    sites%typsite=0
    sites%iats=0
    sites%shiftm(:)=0
  end subroutine alloc


  subroutine fillandcheck(sites,atcf,celcf,boxcf,itapp)
    class(sites_config)::sites
    class(cell_config), intent(inout):: celcf
    class(atom_config),intent(inout)::atcf
    class(box_config),intent(inout)::boxcf
    integer::itapp
    integer::is,ic,i,koo,i1,occs,nocc1,iv,ko1,sitei
    real(double)::xpnp(3,1),cv(3,1),xp(3,1),distis,distmin,xpici
!    real(double)::xpnp(3,1),cv(3,1),xp(3,1),vsatc(3),distis,distmin,xpici
    logical::memeat
    integer,save::itecall=0
    character (len=:),allocatable::ginname
    character :: extension*9
    itecall=itecall+1
    if(celcf%icaltabt.ne.atcf%icaltabt) then
       write (uwrt,*)'incoherence dans icaltabt FILL SITES',celcf%icaltabt,atcf%icaltabt
       call arret_ndm(.true.)
    end if
    write(uwrt,*)rang,'FandC E1'
    call  fill (sites,atcf,celcf,boxcf,ltypesite)

    !  end subroutine fillandcheck

!crc    sites%shiftm(:)=0.
    sites%lgul=.false.
    do is=1,sites%ims
       nocc1=0
!       write(100,*)sites%occ(i)
!       write(200,*)sites%occur(i)
!CRC       if ((sites%occor(is)==1).and.(sites%occ(is)==1)) then
   !       nocc1=nocc1+1
   !       sites%shiftm(1:3)=sites%shiftm(1:3)+sites%vSat(1:3,is)
   !    end if
   !    sites%shiftm(1:3)=sites%shiftm(1:3)/nocc1
!CRC
       if(sites%occ(is).ne.sites%occcur(is)) then
          sites%lgul(is)=.true.
          write(uwrt,*)'change in site occupation NUMBER',is
          write(uwrt,*)' occupations before after',sites%occcur(is),sites%occ(is)
          write(uwrt,*)' occupation types before',sites%typatscur(1:sites%occcur(is),is)
          write(uwrt,*)' occupation types after',sites%typats(1:sites%occ(is),is)
       else
          memeat = all([(count(sites%typats(1:sites%occ(is),is)    == iv) == &
               count(sites%typatscur(1:sites%occ(is),is) == iv), iv = 1, ntyp)])
!memeat = all([(count(sites%typats == iv) == count(sites%typatscur == iv), iv = 1, ntyp)])
!          write(uwrt,*)is,memeat
          if (.not.memeat) then
             sites%lgul(is)=.true.
             write(uwrt,*)'change in site occupations NATURE',is
             block
               integer, allocatable :: h(:)
               integer :: lo, hi,iatl

               lo = min(minval(sites%typats), minval(sites%typatscur))
               hi = max(maxval(sites%typats), maxval(sites%typatscur))
               allocate(h(lo:hi))
               h = 0
               do iatl = 1, sites%occ(is)
                  h(sites%typats(iatl,is)) = h(sites%typats(iatl,is)) + 1
                  h(sites%typatscur(iatl,is)) = h(sites%typatscur(iatl,is)) - 1
               end do
               do iv = lo, hi
                  if (h(iv) /= 0) write(uwrt,*) 'chsite ',is,  h(iv),'type ', iv
               end do
             end block
          end if
       end if
    end do
    if (rang==0) then 
       if (any(sites%lgul)) then
          write(unitsitetrack,*)'EVOL_SITES ', itapp
          do is=1,sites%ims
             if (sites%lgul(is)) then
                write(unitsitetrack,'(I6,I3,*(I3))') is, sites%occ(is), sites%typats(1:sites%occ(is), is)
             end if
          end do
          flush(unitsitetrack)
       end if
    end if
    sites%occcur=sites%occ    
    sites%typatscur=sites%typats
    sites%iatscur(:,:)=sites%iats(:,:)
!crc    write(uwrt,*)'shiftm',sites%shiftm(:)
    if (iteshiftcorr.gt.0)then
       if (mod(itecall,iteshiftcorr)==0) then
          call shiftcorr(atcf,celcf,boxcf)
       end if
    end if
    write(uwrt,*)'itesiteswrite ',itesiteswrite
    if ((itesiteswrite.gt.0).and.(itecall.gt.0))then
       if (mod(itecall,itesiteswrite)==0) then
             write(extension,'(i9.9)') itapp
          ginname='sites'//trim(extension)
          call sites%writegin(boxcf,ginname)
       end if
    end if
    
  end subroutine fillandcheck


  subroutine fill (sites,atcf,celcf,boxcf,lts)
    class(sites_config)::sites
    class(cell_config), intent(inout):: celcf
    class(atom_config),intent(inout)::atcf
    class(box_config),intent(inout)::boxcf
    logical::lts(:)
    integer::is,ic,i,koo,i1,occs,nocc1,iv,ko1,sitei
    real(double)::xpnp(3,1),cv(3,1),xp(3,1),distis,distmin,xpici

      write(uwrt,*)'caltabts',rang
    call caltabtS(celcf,sites,boxcf%lperiod,boxcf)
    sites%occ(:)=0
    do i=1,atcf%im
       if (lts(atcf%ityp(i))) then 
          koo = atcf%ielat(i)                          ! Numero de la cellule
          distmin=1000
          sitei=0
          do is=1,sites%ims
             do i1 = 0, celcf%ncelvois(koo)
                ko1 = celcf%ncel(koo,i1)
                if (ko1==sites%ielat(is)) then
                   xp(:,1)=atcf%xp(:,i)
                   call notperiod(1,xp,xpnp,boxcf%at,boxcf%bg,boxcf%lperiod,lwrite=.true.)
                   !                write(uwrt,*)i,is,xpnp(:,1)
                   call cryst_to_cart (1, xpnp, boxcf%bg, -1) !cart vers cryst cryst vers cart sur cv
                   !                write(uwrt,*)i,is,xpnp(:,1)
                   !                write(uwrt,*)i,is,xpnp(:,1),sites%xps(:,is),xp(:,1)
                   cv(:,1)= xpnp(:,1)-sites%xps(:,is)
                   do ic=1,3
                      if (boxcf%ipbc(ic)==1) then
                         if ( (cv(ic,1).GT.0.5d0).OR.(cv(ic,1).LT.-0.5d0) )then
                            cv(ic,1) = cv(ic,1) - Dble(Nint(cv(ic,1)))
                         end if
                      end if
                   end do
                   call cryst_to_cart (1, cv, boxcf%at, 1) !cryst vers cart sur cv
                   distis=norm2(cv(:,1))
                   if (distis.lt.distmin) then
                      distmin=distis
                      sitei=is
!                      vsatc(:)=cv(:,1)
                   end if
                end if
             end do
          end do
          is=sitei
          sites%occ(is)=sites%occ(is)+1
          occs=sites%occ(is)
!          write(uwrt,*)'occ',is,occs
          sites%iats(occs,is)=i
          sites%typats(occs,is)=atcf%ityp(i)
!          sites%vSat(:,is)=vsatc  ! n'a de sens que pour occ=1
       end if
    end do
  end subroutine fill
  
  subroutine shiftcorr(atcf,celcf,boxcf)
    class(cell_config), intent(inout):: celcf
    class(atom_config),intent(inout)::atcf
    class(box_config),intent(inout)::boxcf
    integer::is,nocc1,iocc1,iat
    real(double),allocatable::X0(:,:),Xf(:,:)
    real(double) :: decal(3)      ! translation détectée (0 -> f)
    real(double) :: Rot(3,3)      ! rotation détectée (0 -> f)
    real(double) :: theta       ! angle de rotation (rad)
    real(double) :: axis(3)     ! axe de rotation (unitaire)
    real(double) :: rmsd_before, rmsd_after
    real(double) :: cm0(3)
       
!    write(uwrt,*)rang,'SCorr'
!    call sitesref%print
    call fill (sitesref,atcf,celcf,boxcf,lbss)
!    write(uwrt,*)rang,'POSTFILL'
!    call sitesref%print
    
    nocc1 = count(sitesref%occ(1:sitesref%ims) == 1)
    allocate(X0(3,nocc1)); allocate(Xf(3,nocc1));
    iocc1=0
    do is=1,sitesref%ims
       if ((sitesref%occor(is)==1).and.(sitesref%occ(is)==1)) then
          iocc1=iocc1+1
          X0(:,iocc1)=sitesref%xps(:,is)
          iat=sitesref%iats(1,is)
          Xf(:,iocc1)=atcf%xp(:,iat)
       end if
    end do
    if (iocc1.ne.nocc1) then
       write(6,*)'ben alors ?'
       call arret_ndm
    end if
    call cryst_to_cart (nocc1,Xf, boxcf%bg, -1) !cart vers cryst cryst vers cart sur cv    call cryst
    
    call  pbc_align_ref(nocc1,X0,Xf,decal,rot,theta,axis,&
                           rmsd_before, rmsd_after,cm0)
    write(uwrt,*)'rmsd before after ',rmsd_before,rmsd_after
!    write(uwrt,*)rang,'PRESCorr'
!    call sitesref%print
    call apply_rigid(sitesref%ims,sitesref%xps(:,:),Rot,cm0,decal)
    call apply_rigid(sites0%ims,sitesref%xps(:,:),Rot,cm0,decal)
 !   write(uwrt,*)rang,'postSCorr'
!    call sitesref%print
    
  end subroutine shiftcorr


  subroutine caltabtS (cell,sites,lperiod,boxcf)
    USE notperiod_mod,only: notperiod
    USE cryst_to_cart_mod,only: cryst_to_cart
    use gen_com_m,only:uwrt,lwrt,lspacendm
#ifdef PARA
    USE Tpara,only:comm_space
#endif

    class(cell_config), intent(inout):: cell
    class(sites_config),intent(inout)::sites
    class(box_config),intent(inout)::boxcf
    logical,intent(in)::lperiod

    integer :: i,  koo,kxyz(3)
    real(double) :: auxyz(3)
    real(double), dimension(:,:), allocatable :: xpnp !
    integer::iml,midnox(3)
    integer::indor,ic,ko1

    midnox(:)=(cell%nox(:)+1)/2
    iml=sites%ims
    if (cell%noxyz==1) then
       do i = 1, iml
          sites%ielat(i) = 1
       end do
    else
       ALLOCATE(xpnp(3,iml))
       call notperiod(iml,sites%xps,xpnp,boxcf%at,boxcf%bg,boxcf%lperiod)       
       if (any(xpnp(:,1:iml).gt.1).or.any(xpnp(:,1:iml).lt.0)) then
          write(uwrt,*)'PLANTE',rang
          write(uwrt,*)'caltabtSSS xpnp <0 ou >1 stop'
          call arret_ndm(.true.)
       end if
       do i = 1, iml
          !     if  ((it.ge.1000).and.(i.lt.20)) write(uwrt,'(I5,3G15.7)')i, xpnp(1,i),xpnp(2,i),xpnp(3,i)
          do ic=1,3
             if  (cell%ismall(ic)) then
                kxyz(ic)=midnox(ic)-1
             else
                auxyz(ic) = xpnp(ic,i)*cell%nox(ic)
                kxyz(ic) = int(auxyz(ic))
                kxyz(ic) = Modulo(kxyz(ic),cell%nox(ic))
             end if
          end do
          koo = 1+kxyz(1)+cell%nox(1)*(kxyz(2)+cell%nox(2)*kxyz(3))

          IF ( (koo.GT.cell%noxyz).OR.(koo.LT.0) ) THEN
             WRITE(0,'(a,i0,a,3g20.12)') &
                  'Problem with SITE ', i, ', x,y,z = ', sites%xps(1:3,i)
             WRITE(0,'(2(a,i0))') ' koo = ', koo, ' - noxyz = ', cell%noxyz
             STOP
          END IF
          sites%ielat(i) = koo
       end do
       DEALLOCATE(xpnp)   ! MODIF CLOUET
    endif
    !    do koo=1,cell%noxyz
    !       write(uwrt,*)'nato',koo,cell%nato(koo)
    !    end do


    return
  end subroutine caltabtS


  subroutine initsites(atcf,boxcf,lvacr)
    use newunit_mod,only:newunit
    class(atom_config),intent(in)::atcf
    class(box_config),intent(in)::boxcf
    character(len=:), allocatable ::  sitesin
    integer::unsitesin
    integer::ibuildsite,ibss
    logical, optional::lvacr
    logical::lvac
    character(len=256) :: sitegin,bsgin
    integer::is
    namelist /inputsites/ltypesite,ibuildsite,sitegin,iteshiftcorr,ibss,bsgin,lbss,itesiteswrite
    lvac=.false.
    if( present(lvacr))lvac=lvacr


    lbss=.true.
    ltypesite(:)=.true.
    iteshiftcorr=0
    ibuildsite=0 ! 1 from atconf ; 2 from gin file
    sitesin='sites.in'
    ibss=-1
    itesiteswrite=-1

    call newunit(unsitesin)
    sitegin = ''
    bsgin   = ''
    open(unit=unsitesin, file=sitesin, status='unknown')
    if (rang==0)then
       call newunit(unitsitetrack)
       open(unit=unitsitetrack, file='SITE_EVOL', status='unknown')
    end if
    read(unsitesin,nml=inputsites)
    close(unsitesin)
    write(uwrt,*) 'ibuildsite =', ibuildsite, ' sitegin = [', trim(sitegin), ']'
    if ((lvac).and.(ibuildsite.ne.2)) then
       write(uwrt,*)'sites must be build with vacancies so ibuildsiteshould be 2'
       call arret_ndm
    end if
    select case (ibuildsite)
    case(1)
       call build_from_atconf(sites0,atcf,boxcf,lts=ltypesite)
    case(2)
       call build_from_gin(sites0, trim(sitegin))
    end select
    if (iteshiftcorr.gt.0)then
       if (ibss==-1) then
          write(uwrt,*)'iteshiftcorr>0 and ibss=-1 STOP'
          call arret_ndm
       end if
       select case (ibss)
       case(0)
          sitesref=sites0
       case(1)
          call build_from_atconf(sitesref,atcf,boxcf,lts=lbss)
       case(2)
          call build_from_gin(sitesref, trim(bsgin))
       end select
    end if
    if (rang==0)then
       write(unitsitetrack,*)'INIT_SITES 0 ', sites0%ims
       do is=1,sites0%ims
          write(unitsitetrack,'(I6,I3,*(I3))') is, sites0%occ(is), sites0%typats(1:sites0%occ(is), is)
       end do
       flush(unitsitetrack)
    end if
!    if (rang==0)then
!       write(uwrt,*)'SITES INIT',rang
!    call sites0%print
!    call sitesref%print
!    end if
  end subroutine initsites
    
  
end module sitesconfig


