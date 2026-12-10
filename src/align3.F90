!=======================================================================
! Détection de la translation (drift) et de la rotation globales entre
! une configuration de référence X0(3,im) et une configuration courante
! Xf(3,im), avec PBC (boîte orthorhombique).
!
! Xf n'est PAS modifiée : c'est la référence X0 qui est translatée et
! tournée pour suivre Xf.
!
!  1. Unwrap de Xf par rapport à X0 (image minimale atome par atome)
!  2. Translation = déplacement du centre de masse
!  3. Rotation optimale X0 -> Xf (moindres carrés pondérés), par la
!     méthode des quaternions de Horn ; valeurs propres 4x4 par Jacobi
!  4. X0c = R (X0 - cm0) + cmf, placé dans la même image que Xf :
!     u = Xf - X0c donne directement le déplacement "interne" (vibration),
!     sans correction PBC supplémentaire.
!
! Hypothèse : le déplacement total de chaque atome (vibration + drift
! + rotation) reste < L/2 dans chaque direction. Sinon, il faut
! dérouler Xf avec les image flags avant d'appeler la routine.
!=======================================================================
module align_ref_mod
  USE T_kind_param_m,only:double,long
  USE gen_com_m, only:rang,uwrt
  implicit none


contains


  
  subroutine pbc_align_ref(im, X0, Xf, dcm, R, theta, axis, &
                           rmsd_before, rmsd_after,cm0_out)
    integer,  intent(in)  :: im
    real(double), intent(in)  :: X0(3,im), Xf(3,im)
                                         ! ici, gardée pour l'option repli)
    real(double), intent(out) :: dcm(3)      ! translation détectée (0 -> f)
    real(double), intent(out) :: R(3,3)      ! rotation détectée (0 -> f)
    real(double), intent(out) :: theta       ! angle de rotation (rad)
    real(double), intent(out) :: axis(3)     ! axe de rotation (unitaire)
    real(double), intent(out) :: rmsd_before, rmsd_after
    real(double), intent(out) :: cm0_out(3)
    real(double), allocatable :: Xu(:,:), Xr(:,:), wt(:)
    real(double) :: cm0(3), cmf(3), a(3), b(3), S(3,3), N(4,4), V(4,4), ev(4)
    real(double) :: q(4), qn, d(3)
    integer  :: i, k

    allocate(Xu(3,im), Xr(3,im), wt(im))
!    if (present(w)) then
!       wt = w / sum(w)
!    else
       wt = 1.0 / real(im)
!    end if

    ! --- 1. Unwrap de Xf par rapport à X0 (image minimale) -------------
    do i = 1, im
       d = Xf(:,i) - X0(:,i)
       d = d -  anint(d )
       Xu(:,i) = X0(:,i) + d
    end do

    ! --- 2. Centres de masse et translation --------------------------
    do k = 1, 3
       cm0(k) = sum(wt * X0(k,:))
       cmf(k) = sum(wt * Xu(k,:))
    end do
    dcm = cmf - cm0

    rmsd_before = sqrt(sum(wt * sum((Xu - X0)**2, dim=1)))

    ! --- 3. Matrice de corrélation S(a,b) = sum w a_a b_b ------------
    !     a = référence centrée (X0), b = courante centrée (Xu)
    !     -> R optimale telle que R a ≈ b  (rotation X0 -> Xf)
    S = 0.0
    do i = 1, im
       a = X0(:,i) - cm0
       b = Xu(:,i) - cmf
       do k = 1, 3
          S(k,:) = S(k,:) + wt(i) * a(k) * b(:)
       end do
    end do

    ! Matrice symétrique 4x4 de Horn
    N(1,1) =  S(1,1) + S(2,2) + S(3,3)
    N(2,2) =  S(1,1) - S(2,2) - S(3,3)
    N(3,3) = -S(1,1) + S(2,2) - S(3,3)
    N(4,4) = -S(1,1) - S(2,2) + S(3,3)
    N(1,2) = S(2,3) - S(3,2);  N(2,1) = N(1,2)
    N(1,3) = S(3,1) - S(1,3);  N(3,1) = N(1,3)
    N(1,4) = S(1,2) - S(2,1);  N(4,1) = N(1,4)
    N(2,3) = S(1,2) + S(2,1);  N(3,2) = N(2,3)
    N(2,4) = S(3,1) + S(1,3);  N(4,2) = N(2,4)
    N(3,4) = S(2,3) + S(3,2);  N(4,3) = N(3,4)

    call jacobi4(N, ev, V)
    q = V(:, maxloc(ev, dim=1))          ! quaternion optimal
    if (q(1) < 0.0) q = -q
    q = q / sqrt(sum(q**2))

    R(1,1) = q(1)**2 + q(2)**2 - q(3)**2 - q(4)**2
    R(2,2) = q(1)**2 - q(2)**2 + q(3)**2 - q(4)**2
    R(3,3) = q(1)**2 - q(2)**2 - q(3)**2 + q(4)**2
    R(1,2) = 2.0*(q(2)*q(3) - q(1)*q(4))
    R(2,1) = 2.0*(q(2)*q(3) + q(1)*q(4))
    R(1,3) = 2.0*(q(2)*q(4) + q(1)*q(3))
    R(3,1) = 2.0*(q(2)*q(4) - q(1)*q(3))
    R(2,3) = 2.0*(q(3)*q(4) - q(1)*q(2))
    R(3,2) = 2.0*(q(3)*q(4) + q(1)*q(2))

    theta = 2.0 * acos(min(1.0, q(1)))
    qn = sqrt(sum(q(2:4)**2))
    if (qn > 1.0e-14) then
       axis = q(2:4) / qn
    else
       axis = (/ 0.0, 0.0, 1.0 /)
    end if

    ! --- 4. Référence recalée : Xr = R (X0 - cm0) + cmf ----------------
    do i = 1, im
       Xr(:,i) = matmul(R, X0(:,i) - cm0) + cmf
    end do
    rmsd_after = sqrt(sum(wt * sum((Xu - Xr)**2, dim=1)))

    ! Placement dans l'image de Xf : X0c - Xf = Xr - Xu (petit vecteur)
!    do i = 1, im
!       X0c(:,i) = Xf(:,i) + (Xr(:,i) - Xu(:,i))
!    end do

    ! Option : replier plutôt X0c dans [lo, lo+box)
    ! do i = 1, im
    !    X0c(:,i) = lo + modulo(X0c(:,i) - lo, box)
    ! end do

    cm0_out = cm0
    deallocate(Xu, Xr, wt)
    block
      real(double), parameter :: rad2deg = 180.0 / acos(-1.0)
      real(double) :: rotvec(3), roll, pitch, yaw, darc
      
      ! Translation
      if (rang==0) write(uwrt,'(a,3f12.6,a,f12.6)') ' translation dcm =', dcm, '   |dcm| =', &
           sqrt(sum(dcm**2))
      
      ! Rotation : angle et axe
      if (rang==0) write(uwrt,'(a,f12.6,a,3f10.6)') ' rotation theta (deg) =', theta*rad2deg, &
           '   axe =', axis
      
      ! Vecteur rotation (deg) ~ angles autour de x, y, z si theta petit
      rotvec = theta * axis * rad2deg
      if (rang==0) write(uwrt,'(a,3f12.6)') ' vecteur rotation (deg) =', rotvec
      
      ! Angles d'Euler ZYX (R = Rz(yaw) Ry(pitch) Rx(roll))
!      pitch = asin(max(-1.0, min(1.0, -R(3,1))))
!      roll  = atan2(R(3,2), R(3,3))
!      yaw   = atan2(R(2,1), R(1,1))
!      if (rang==0) write(uwrt,'(a,3f12.6)') ' Euler roll,pitch,yaw (deg) =', &
!           roll*rad2deg, pitch*rad2deg, yaw*rad2deg
      
      ! Déplacement dû à la rotation en bord de boîte (~ theta * L/2)
      darc = theta * 0.5! * maxval(box)
      if (rang==0) write(uwrt,'(a,f12.6)') ' deplacement rotation a L/2 =', darc

      ! Qualité
      if (rang==0) write(uwrt,'(a,2f12.6)') ' RMSD avant / apres =', rmsd_before, rmsd_after
    end block
  end subroutine pbc_align_ref

  !---------------------------------------------------------------------
  ! Diagonalisation d'une matrice symétrique 4x4 par Jacobi cyclique.
  ! En sortie : ev = valeurs propres, V(:,k) = vecteurs propres.
  !---------------------------------------------------------------------
  subroutine jacobi4(Ain, ev, V)
    real(double), intent(in)  :: Ain(4,4)
    real(double), intent(out) :: ev(4), V(4,4)
    real(double) :: A(4,4), th, t, c, s, x, y, off
    integer  :: p, q, k, sweep

    A = Ain
    V = 0.0
    do k = 1, 4
       V(k,k) = 1.0
    end do

    do sweep = 1, 100
       off = 0.0
       do p = 1, 3
          do q = p+1, 4
             off = off + A(p,q)**2
          end do
       end do
       if (off < 1.0e-30) exit

       do p = 1, 3
          do q = p+1, 4
             if (abs(A(p,q)) < 1.e-20) cycle
             th = (A(q,q) - A(p,p)) / (2.0 * A(p,q))
             t  = sign(1.0_double, th) / (abs(th) + sqrt(th*th + 1.0))
             c  = 1.0 / sqrt(t*t + 1.0)
             s  = t * c
             do k = 1, 4                     ! A <- A J
                x = A(k,p);  y = A(k,q)
                A(k,p) = c*x - s*y
                A(k,q) = s*x + c*y
             end do
             do k = 1, 4                     ! A <- J^T A
                x = A(p,k);  y = A(q,k)
                A(p,k) = c*x - s*y
                A(q,k) = s*x + c*y
             end do
             do k = 1, 4                     ! V <- V J
                x = V(k,p);  y = V(k,q)
                V(k,p) = c*x - s*y
                V(k,q) = s*x + c*y
             end do
          end do
       end do
    end do

    do k = 1, 4
       ev(k) = A(k,k)
    end do
  end subroutine jacobi4

subroutine apply_rigid(N, X2, R, cm0, dcm)
  integer,  intent(in)  :: N
  real(double), intent(inout)  :: X2(3,N)
  real(double), intent(in)  ::  R(3,3), cm0(3), dcm(3)
!  real(double), intent(out) :: X2c(3,N)

  real(double) :: d(3)
  integer  :: i,ic
  do i = 1, N
     d = X2(:,i) - cm0
     d = d - anint(d )          ! image la plus proche de cm0
     X2(:,i) = matmul(R, d) + cm0 + dcm
     do ic=1,3
        if (X2(ic,i).ge.1.) x2(ic,i)=x2(ic,i)-1.
        if (X2(ic,i).lt.0.) x2(ic,i)=x2(ic,i)+1
     end do
  end do
end subroutine apply_rigid
  
end module align_ref_mod
