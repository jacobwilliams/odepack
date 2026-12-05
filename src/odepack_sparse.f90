!> The Yale sparse matrix package (ODRV, CDRV and their routines), and JGROUP.
module odepack_sparse
use odepack_kinds, only: wp
implicit none
private
public :: adjlr
public :: cdrv
public :: cntnzu
public :: jgroup
public :: nsfc
public :: odrv
contains
!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine computes an adjustment, LDIF, to the required
!! integer storage space in IWK (sparse matrix work space).
!!
!! It is called only if the word length ratio is LRAT = 1.
!! This is to account for the possibility that the symbolic LU phase
!! may require more storage than the numerical LU and solution phases.
!!
!-----------------------------------------------------------------------
recursive subroutine adjlr(N,Isp,Ldif)

    integer,intent(in)  :: N
    integer,intent(in)  :: Isp(*)
    integer,intent(out) :: Ldif

    integer :: ip , jlmax , jumax , lnfc , lsfc , nzlu

    ip = 2*N + 1

    ! Get JLMAX = IJL(N) and JUMAX = IJU(N) (sizes of JL and JU). -------
    !
    jlmax = Isp(ip)
    jumax = Isp(ip+ip)

    ! NZLU = (size of L) + (size of U) = (IL(N+1)-IL(1)) + (IU(N+1)-IU(1)).
    !
    nzlu = Isp(N+1) - Isp(1) + Isp(ip+N+1) - Isp(ip+1)
    lsfc = 12*N + 3 + 2*max(jlmax,jumax)
    lnfc = 9*N + 2 + jlmax + jumax + nzlu
    Ldif = max(0,lsfc-lnfc)

end subroutine adjlr

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!! cdrv(3f) - [M_odepack ] driver for solving sparse non-symmetric
!!            systems of linear equations
!!
!!### DESCRIPTION
!!   driver for subroutines for solving sparse nonsymmetric systems of
!!   linear equations (compressed pointer storage)
!!
!!### PARAMETERS
!!
!!    class abbreviations are--
!!       n - integer variable
!!       f - real variable
!!       v - supplies a value to the driver
!!       r - returns a result from the driver
!!       i - used internally by the driver
!!       a - array
!!
!!### class - parameter
!!
!!   the nonzero entries of the coefficient matrix m are stored
!!   row-by-row in the array a.  to identify the individual nonzero
!!   entries in each row, we need to know in which column each entry
!!   lies.  the column indices which correspond to the nonzero entries
!!   of m are stored in the array ja.  i.e., if  a(k) = m(i,j),  then
!!   ja(k) = j.  in addition, we need to know where each row starts and
!!   how long it is.  the index positions in ja and a where the rows of
!!   m begin are stored in the array ia.  i.e., if m(i,j) is the first
!!   nonzero entry (stored) in the i-th row and a(k) = m(i,j),  then
!!   ia(i) = k.  moreover, the index in ja and a of the first location
!!   following the last element in the last row is stored in ia(n+1).
!!   thus, the number of entries in the i-th row is given by
!!   ia(i+1) - ia(i),  the nonzero entries of the i-th row are stored
!!   consecutively in
!!```text
!!            a(ia(i)),  a(ia(i)+1),  ..., a(ia(i+1)-1),
!!```
!!   and the corresponding column indices are stored consecutively in
!!```text
!!            ja(ia(i)), ja(ia(i)+1), ..., ja(ia(i+1)-1).
!!```
!!   for example, the 5 by 5 matrix
!!```text
!!                ( 1. 0. 2. 0. 0.)
!!                ( 0. 3. 0. 0. 0.)
!!            m = ( 0. 4. 5. 6. 0.)
!!                ( 0. 0. 0. 7. 0.)
!!                ( 0. 0. 0. 8. 9.)
!!```
!!   would be stored as
!!```text
!!               - 1  2  3  4  5  6  7  8  9
!!            ---+--------------------------
!!            ia - 1  3  4  7  8 10
!!            ja - 1  3  2  2  3  4  4  4  5
!!             a - 1. 2. 3. 4. 5. 6. 7. 8. 9.         .
!!```
!!
!!```text
!!     nv    - n     - number of variables/equations.
!!     fva   - a     - nonzero entries of the coefficient matrix m, stored
!!           -           by rows.
!!           -           size = number of nonzero entries in m.
!!     nva   - ia    - pointers to delimit the rows in a.
!!           -           size = n+1.
!!     nva   - ja    - column numbers corresponding to the elements of a.
!!           -           size = size of a.
!!     fva   - b     - right-hand side b.  b and z can the same array.
!!           -           size = n.
!!     fra   - z     - solution x.  b and z can be the same array.
!!           -           size = n.
!!```
!!
!!   the rows and columns of the original matrix m can be
!!   reordered (e.g., to reduce fillin or ensure numerical stability)
!!   before calling the driver.  if no reordering is done, then set
!!   r(i) = c(i) = ic(i) = i  for i=1,...,n.  the solution z is returned
!!   in the original order.
!!
!!   if the columns have been reordered (i.e.,  c(i).ne.i  for some
!!   i), then the driver will call a subroutine (nroc) which rearranges
!!   each row of ja and a, leaving the rows in the original order, but
!!   placing the elements of each row in increasing order with respect
!!   to the new ordering.  if  path.ne.1,  then nroc is assumed to have
!!   been called already.
!!
!!```text
!! nva   - r     - ordering of the rows of m.
!!       -           size = n.
!! nva   - c     - ordering of the columns of m.
!!       -           size = n.
!! nva   - ic    - inverse of the ordering of the columns of m.  i.e.,
!!       -           ic(c(i)) = i  for i=1,...,n.
!!       -           size = n.
!!```
!!
!!   the solution of the system of linear equations is divided into
!!   three stages --
!!
!!```text
!!      nsfc -- the matrix m is processed symbolically to determine where
!!               fillin will occur during the numeric factorization.
!!      nnfc -- the matrix m is factored numerically into the product ldu
!!               of a unit lower triangular matrix l, a diagonal matrix
!!               d, and a unit upper triangular matrix u, and the system
!!               mx = b  is solved.
!!      nnsc -- the linear system  mx = b  is solved using the ldu
!!  or           factorization from nnfc.
!!      nntc -- the transposed linear system  mt x = b  is solved using
!!               the ldu factorization from nnf.
!!```
!!
!!   for several systems whose coefficient matrices have the same
!!   nonzero structure, nsfc need be done only once (for the first
!!   system).  then nnfc is done once for each additional system.  for
!!   several systems with the same coefficient matrix, nsfc and nnfc
!!   need be done only once (for the first system).  then nnsc or nntc
!!   is done once for each additional right-hand side.
!!```text
!! nv    - path  - path specification.  values and their meanings are --
!!       -           1  perform nroc, nsfc, and nnfc.
!!       -           2  perform nnfc only  (nsfc is assumed to have been
!!       -               done in a manner compatible with the storage
!!       -               allocation used in the driver).
!!       -           3  perform nnsc only  (nsfc and nnfc are assumed to
!!       -               have been done in a manner compatible with the
!!       -               storage allocation used in the driver).
!!       -           4  perform nntc only  (nsfc and nnfc are assumed to
!!       -               have been done in a manner compatible with the
!!       -               storage allocation used in the driver).
!!       -           5  perform nroc and nsfc.
!!```
!!
!!   various errors are detected by the driver and the individual
!!   subroutines.
!!
!!```text
!! nr    - flag  - error flag.  values and their meanings are --
!!       -             0     no errors detected
!!       -             n+k   null row in a  --  row = k
!!       -            2n+k   duplicate entry in a  --  row = k
!!       -            3n+k   insufficient storage in nsfc  --  row = k
!!       -            4n+1   insufficient storage in nnfc
!!       -            5n+k   null pivot  --  row = k
!!       -            6n+k   insufficient storage in nsfc  --  row = k
!!       -            7n+1   insufficient storage in nnfc
!!       -            8n+k   zero pivot  --  row = k
!!       -           10n+1   insufficient storage in cdrv
!!       -           11n+1   illegal path specification
!!```
!!
!!   working storage is needed for the factored form of the matrix
!!   m plus various temporary vectors.  the arrays isp and rsp should be
!!   equivalenced.  integer storage is allocated from the beginning of
!!   isp and real storage from the end of rsp.
!!
!!```text
!!        nv    - nsp   - declared dimension of rsp.  nsp generally must
!!                        be larger than  8n+2 + 2k  (where  k = (number of
!!                        nonzero entries in m)).
!!        nvira - isp   - integer working storage divided up into various arrays
!!                        needed by the subroutines.  isp and rsp should be
!!                        equivalenced.
!!                             size = lratio*nsp.
!!        fvira - rsp   - real working storage divided up into various arrays
!!                        needed by the subroutines.  isp and rsp should be
!!                        equivalenced.
!!                             size = nsp.
!!        nr    - esp   - if sufficient storage was available to perform the
!!                        symbolic factorization (nsfc), then esp is set to
!!                        the amount of excess storage provided (negative if
!!                        insufficient storage was available to perform the
!!                        numeric factorization (nnfc)).
!!```
!!
!-----------------------------------------------------------------------
recursive subroutine cdrv(N,R,C,Ic,Ia,Ja,A,B,Z,Nsp,Isp,Rsp,Esp,Path,Flag)
    !
    integer, intent(in) :: N
    integer, intent(inout) :: R(*)
    integer, intent(in) :: C(*)
    integer, intent(in) :: Ic(*)
    integer, intent(in) :: Ia(*)
    integer, intent(inout) :: Ja(*)
    real(wp), intent(inout) :: A(*)
    real(wp), intent(in) :: B(*)
    real(wp), intent(inout) :: Z(*)
    integer,intent(inout) :: Isp(*)
    integer,intent(in)    :: Nsp
    real(wp), intent(inout) :: Rsp(*)
    integer,intent(out)   :: Esp
    integer,intent(in)    :: Path
    integer,intent(inout) :: Flag
    !
    integer :: ar, d, i, ijl, iju, il, ira, irac, irl, iru, iu, j, jl, jlmax, jra, jrl, jru, ju, jumax, jutmp, l,  &
             & lmax, max, q, row, tmp, u, umax
    integer, parameter :: lratio = 2   !! integers per real
    !
    !   set lratio equal to the ratio between the length of floating point
    !   and integer array data.  e. g., lratio = 1 for (real, integer),
    !   lratio = 2 for (double precision, integer)
    !
    !
    if ( Path<1 .or. 5<Path ) then
        !  ** error.. illegal path specification
        Flag = 11*N + 1
        return
    else
        ! ### ***initialize and divide up temporary storage  *******************
        il = 1
        ijl = il + (N+1)
        iu = ijl + N
        iju = iu + (N+1)
        irl = iju + N
        jrl = irl + N
        jl = jrl + N
        !
        !   ******  reorder a if necessary, call nsfc if flag is set  ***********
        if ( (Path-1)*(Path-5)==0 ) then
            max = (lratio*Nsp+1-jl) - (N+1) - 5*N
            jlmax = max/2
            q = jl + jlmax
            ira = q + (N+1)
            jra = ira + N
            irac = jra + N
            iru = irac + N
            jru = iru + N
            jutmp = jru + N
            jumax = lratio*Nsp + 1 - jutmp
            Esp = max/lratio
            if ( jlmax<=0 .or. jumax<=0 ) then
                !  ** error.. insufficient storage
                Flag = 10*N + 1
                return
            endif
            !
            do i = 1 , N
                if ( C(i)/=i ) then
                    ar = Nsp + 1 - N
                    call nroc(N,Ic,Ia,Ja,A,Isp(il),Rsp(ar),Isp(iu),Flag)
                    if ( Flag==0 ) exit
                       !  ** error.. error detected in nroc, nsfc, nnfc, or nnsc
                    return
                endif
            enddo
            !
            call nsfc(N,R,Ic,Ia,Ja,jlmax,Isp(il),Isp(jl),Isp(ijl),jumax,Isp(iu),Isp(jutmp),Isp(iju),Isp(q),Isp(ira),Isp(jra), &
                      Isp(irac), &
                    & Isp(irl),Isp(jrl),Isp(iru),Isp(jru),Flag)
            if ( Flag/=0 ) then
                !  ** error.. error detected in nroc, nsfc, nnfc, or nnsc
                return
            endif
            !   ******  move ju next to jl  *****************************************
            jlmax = Isp(ijl+N-1)
            ju = jl + jlmax
            jumax = Isp(iju+N-1)
            if ( jumax>0 ) then
                do j = 1 , jumax
                    Isp(ju+j-1) = Isp(jutmp+j-1)
                enddo
            endif
        endif
        !
        !   ******  call remaining subroutines  *********************************
        jlmax = Isp(ijl+N-1)
        ju = jl + jlmax
        jumax = Isp(iju+N-1)
        l = (ju+jumax-2+lratio)/lratio + 1
        lmax = Isp(il+N) - 1
        d = l + lmax
        u = d + N
        row = Nsp + 1 - N
        tmp = row - N
        umax = tmp - u
        Esp = umax - (Isp(iu+N)-1)
        !
        if ( (Path-1)*(Path-2)==0 ) then
            if ( umax<0 ) then
                !  ** error.. insufficient storage
                Flag = 10*N + 1
                return
            endif
            call nnfc(N,R,C,Ic,Ia,Ja,A,Z,B,lmax,Isp(il),Isp(jl),Isp(ijl),Rsp(l),Rsp(d),umax,Isp(iu),Isp(ju),Isp(iju),Rsp(u), &
                      Rsp(row),&
                    & Rsp(tmp),Isp(irl),Isp(jrl),Flag)
            if ( Flag/=0 ) then
                !  ** error.. error detected in nroc, nsfc, nnfc, or nnsc
                return
            endif
        endif
        !
        if ( (Path-3)==0 ) call nnsc(N,R,C,Isp(il),Isp(jl),Isp(ijl),Rsp(l),Rsp(d),Isp(iu),Isp(ju),Isp(iju),Rsp(u),Z,B,Rsp(tmp))
        !
        if ( (Path-4)==0 ) call nntc(N,R,C,Isp(il),Isp(jl),Isp(ijl),Rsp(l),Rsp(d),Isp(iu),Isp(ju),Isp(iju),Rsp(u),Z,B,Rsp(tmp))
        return
    endif
    !
end subroutine cdrv

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine counts the number of nonzero elements in the strict
!! upper triangle of the matrix M + M(transpose), where the sparsity
!! structure of M is given by pointer arrays IA and JA.
!!
!! This is needed to compute the storage requirements for the
!! sparse matrix reordering operation in ODRV.

!-----------------------------------------------------------------------
recursive subroutine cntnzu(N,Ia,Ja,Nzsut)
    !
    integer , intent(in)  :: N
    integer , intent(in)  :: Ia(*)
    integer , intent(in)  :: Ja(*)
    integer , intent(out) :: Nzsut
    !
    integer :: ii , j , jj , jmax , jmin , k , kmax , kmin , num
    !
    num = 0
    OUTER: do ii = 1 , N
        jmin = Ia(ii)
        jmax = Ia(ii+1) - 1
        if ( jmin<=jmax ) then
            MAIN: do j = jmin , jmax
                if ( Ja(j)<ii ) then
                    jj = Ja(j)
                    kmin = Ia(jj)
                    kmax = Ia(jj+1) - 1
                    if ( kmin<=kmax ) then
                        do k = kmin , kmax
                            if ( Ja(k)==ii ) cycle MAIN
                        enddo
                    endif
                elseif ( Ja(j)==ii ) then
                    cycle MAIN
                endif
                num = num + 1
            enddo MAIN
        endif
    enddo OUTER
    Nzsut = num
end subroutine cntnzu

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!  md -- minimum degree algorithm (based on element model)
!!
!!### description
!!
!!    md finds a minimum degree ordering of the rows and columns of a
!!    general sparse matrix m stored in (ia,ja,a) format.
!!    when the structure of m is nonsymmetric, the ordering is that
!!    obtained for the symmetric matrix  m + m-transpose.
!!
!!
!!### additional parameters
!!
!!    MAX
!!
!!    : declared dimension of the one-dimensional arrays v and l.
!!    max must be at least  n+2k,  where k is the number of
!!    nonzeroes in the strict upper triangle of m + m-transpose
!!
!!    V
!!
!!    : integer one-dimensional work array.  dimension = max
!!
!!    L
!!
!!    : integer one-dimensional work array.  dimension = max
!!
!!    HEAD
!!
!!    : integer one-dimensional work array.  dimension = n
!!
!!    LAST
!!
!!    : integer one-dimensional array used to return the permutation
!!    of the rows and columns of m corresponding to the minimum
!!    degree ordering.  dimension = n
!!
!!    NEXT
!!
!!    : integer one-dimensional array used to return the inverse of
!!    the permutation returned in last.  dimension = n
!!
!!    MARK
!!
!!    : integer one-dimensional work array (may be the same as v).
!!    dimension = n
!!
!!    FLAG
!!
!!    : integer error flag.  values and their meanings are -
!!
!!             0     no errors detected
!!             9n+k  insufficient storage in md
!!
!!
!!### definitions of internal parameters
!!```text
!!    ---------+---------------------------------------------------------
!!    v(s)     - value field of list entry
!!    ---------+---------------------------------------------------------
!!    l(s)     - link field of list entry  (0 =) end of list)
!!    ---------+---------------------------------------------------------
!!    l(vi)    - pointer to element list of uneliminated vertex vi
!!    ---------+---------------------------------------------------------
!!    l(ej)    - pointer to boundary list of active element ej
!!    ---------+---------------------------------------------------------
!!    head(d)  - vj =) vj head of d-list d
!!             -  0 =) no vertex in d-list d
!!
!!
!!             -                  vi uneliminated vertex
!!             -          vi in ek           -       vi not in ek
!!    ---------+-----------------------------+---------------------------
!!    next(vi) - undefined but nonnegative   - vj =) vj next in d-list
!!             -                             -  0 =) vi tail of d-list
!!    ---------+-----------------------------+---------------------------
!!    last(vi) - (not set until mdp)         - -d =) vi head of d-list d
!!             --vk =) compute degree        - vj =) vj last in d-list
!!             - ej =) vi prototype of ej    -  0 =) vi not in any d-list
!!             -  0 =) do not compute degree -
!!    ---------+-----------------------------+---------------------------
!!    mark(vi) - mark(vk)                    - nonneg. tag .lt. mark(vk)
!!
!!
!!             -                   vi eliminated vertex
!!             -      ei active element      -           otherwise
!!    ---------+-----------------------------+---------------------------
!!    next(vi) - -j =) vi was j-th vertex    - -j =) vi was j-th vertex
!!             -       to be eliminated      -       to be eliminated
!!    ---------+-----------------------------+---------------------------
!!    last(vi) -  m =) size of ei = m        - undefined
!!    ---------+-----------------------------+---------------------------
!!    mark(vi) - -m =) overlap count of ei   - undefined
!!             -       with ek = m           -
!!             - otherwise nonnegative tag   -
!!             -       .lt. mark(vk)         -
!!```
!!
!-----------------------------------------------------------------------
recursive subroutine md(N,Ia,Ja,Max,V,L,Head,Last,Next,Mark,Flag)

    integer, intent(in) :: N
    integer, intent(in) :: Ia(*)
    integer, intent(in) :: Ja(*)
    integer, intent(in) :: Max
    integer, intent(inout) :: V(*)
    integer, intent(inout) :: L(*)
    integer,intent(inout) :: Head(*)
    integer,intent(inout) :: Last(*)
    integer,intent(inout) :: Next(*)
    integer, intent(inout) :: Mark(*)
    integer, intent(inout) :: Flag

    integer :: dmin, k, tag, tail
    integer :: vk   !! vertex k, which becomes element k (formerly EK, an EQUIVALENCE alias)


    !----initialization
    tag = 0
    call mdi(N,Ia,Ja,Max,V,L,Head,Last,Next,Mark,tag,Flag)
    if ( Flag/=0 ) return
    !
    k = 0
    dmin = 1
    !
    !----while  k .lt. n  do
    do while ( k<N )
        !
        !------search for vertex of minimum degree
        do while ( Head(dmin)<=0 )
            dmin = dmin + 1
        enddo
        !
        !------remove vertex vk of minimum degree from degree list
        vk = Head(dmin)
        Head(dmin) = Next(vk)
        if ( Head(dmin)>0 ) Last(Head(dmin)) = -dmin
        !
        !------number vertex vk, adjust tag, and tag vk
        k = k + 1
        Next(vk) = -k
        Last(vk) = dmin - 1
        tag = tag + Last(vk)
        Mark(vk) = tag
        !
        !------form element ek from uneliminated neighbors of vk
        call mdm(vk,tail,V,L,Last,Next,Mark)
        !
        !------purge inactive elements and do mass elimination
        call mdp(k,vk,tail,V,L,Head,Last,Next,Mark)
        !
        !------update degrees of uneliminated vertices in ek
        !
        call mdu(vk,dmin,V,L,Head,Last,Next,Mark)
    enddo
    !
    !----generate inverse permutation from permutation
    do k = 1, N
        Next(k) = -Next(k)
        Last(Next(k)) = k
    enddo

end subroutine md

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!  mdi -- initialization

!-----------------------------------------------------------------------
recursive subroutine mdi(N,Ia,Ja,Max,V,L,Head,Last,Next,Mark,Tag,Flag)
    !
    integer,intent(in)    :: N
    integer,intent(in)    :: Ia(*)
    integer,intent(in)    :: Ja(*)
    integer,intent(in)    :: Max
    integer,intent(inout) :: V(*)
    integer,intent(inout) :: L(*)
    integer,intent(inout) :: Head(*)
    integer,intent(out)   :: Last(*)
    integer,intent(inout) :: Next(*)
    integer,intent(inout) :: Mark(*)
    integer,intent(in)    :: Tag
    integer, intent(inout) :: Flag
    !
    integer :: dvi, j, jmax, jmin, k, kmax, lvk, nextvi, sfs, vi, vj
       !
       !----initialize degrees, element lists, and degree lists
    do vi = 1 , N
        Mark(vi) = 1
        L(vi) = 0
        Head(vi) = 0
    enddo
    sfs = N + 1
    !
    !----create nonzero structure
    !----for each nonzero entry a(vi,vj)
    do vi = 1 , N
        jmin = Ia(vi)
        jmax = Ia(vi+1) - 1
        if ( jmin<=jmax ) then
            MINMAX: do j = jmin , jmax
                vj = Ja(j)
                if ( vj<vi ) then
                    !
                    !------if a(vi,vj) is in strict lower triangle
                    !------check for previous occurrence of a(vj,vi)
                    lvk = vi
                    kmax = Mark(vi) - 1
                    if ( kmax/=0 ) then
                        do k = 1 , kmax
                            lvk = L(lvk)
                            if ( V(lvk)==vj ) cycle MINMAX
                        enddo
                    endif
                elseif ( vj==vi ) then
                    cycle
                endif
                !----for unentered entries a(vi,vj)
                if ( sfs>=Max ) then
                    !
                    !  ** error-  insufficient storage
                    Flag = 9*N + vi
                    return
                else
                    !
                    !------enter vj in element list for vi
                    Mark(vi) = Mark(vi) + 1
                    V(sfs) = vj
                    L(sfs) = L(vi)
                    L(vi) = sfs
                    sfs = sfs + 1
                    !
                    !------enter vi in element list for vj
                    Mark(vj) = Mark(vj) + 1
                    V(sfs) = vi
                    L(sfs) = L(vj)
                    L(vj) = sfs
                    sfs = sfs + 1
                endif
            enddo MINMAX
        endif
    enddo
    !
    !----create degree lists and initialize mark vector
    do vi = 1 , N
        dvi = Mark(vi)
        Next(vi) = Head(dvi)
        Head(dvi) = vi
        Last(vi) = -dvi
        nextvi = Next(vi)
        if ( nextvi>0 ) Last(nextvi) = vi
        Mark(vi) = Tag
    enddo

end subroutine mdi

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!  mdm -- form element from uneliminated neighbors of vk
!!
!-----------------------------------------------------------------------
recursive subroutine mdm(Vk,Tail,V,L,Last,Next,Mark)

    integer,intent(in)    :: Vk
    integer,intent(inout) :: Tail
    integer,intent(in)    :: V(*)
    integer,intent(inout) :: L(*)
    integer,intent(in)    :: Last(*)
    integer,intent(in)    :: Next(*)
    integer,intent(inout) :: Mark(*)

    integer :: b, blp, blpmax, lb, ls, s, tag, vb
    integer :: vs   !! a vertex, or the element it has become (formerly also ES, an EQUIVALENCE alias)

    !
    !----initialize tag and list of uneliminated neighbors
    tag = Mark(Vk)
    Tail = Vk
    !
    !----for each vertex/element vs/es in element list of vk
    ls = L(Vk)
    do
        s = ls
        if ( s==0 ) then
            !
            !----terminate list of uneliminated neighbors
            L(Tail) = 0
            exit
        else
            ls = L(s)
            vs = V(s)
            if ( Next(vs)<0 ) then
                !
                !------if es is active element, then ...
                !--------for each vertex vb in boundary list of element es
                lb = L(vs)
                blpmax = Last(vs)
                do blp = 1, blpmax
                    b = lb
                    lb = L(b)
                    vb = V(b)
                    !
                    !----------if vb is untagged vertex, then tag and append to list of
                    !----------uneliminated neighbors
                    if ( Mark(vb)<tag ) then
                        Mark(vb) = tag
                        L(Tail) = b
                        Tail = b
                    endif
                enddo
                !
                !--------mark es inactive
                !
                Mark(vs) = tag
            else
                !
                !------if vs is uneliminated vertex, then tag and append to list of
                !------uneliminated neighbors
                Mark(vs) = tag
                L(Tail) = s
                Tail = s
            endif
        endif
    enddo

end subroutine mdm

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!  mdp -- purge inactive elements and do mass elimination
!!
!-----------------------------------------------------------------------
recursive subroutine mdp(K,Ek,Tail,V,L,Head,Last,Next,Mark)
    !
    integer,intent(inout) :: K
    integer,intent(in)    :: Ek
    integer,intent(inout) :: Tail
    integer,intent(inout) :: V(*)
    integer,intent(inout) :: L(*)
    integer,intent(out)   :: Head(*)
    integer,intent(inout) :: Last(*)
    integer,intent(inout) :: Next(*)
    integer,intent(inout) :: Mark(*)
    !
    integer :: es, evi, i, ilp, ilpmax, li, ls, lvi, s, tag, vi
    integer :: free
    free = -1
    !
    !----initialize tag
    tag = Mark(Ek)
    !
    !----for each vertex vi in ek
    li = Ek
    ilpmax = Last(Ek)
    if ( ilpmax>0 ) then
        do ilp = 1, ilpmax
            i = li
            li = L(i)
            vi = V(li)
            !
            !------remove vi from degree list
            if ( Last(vi)/=0 ) then
                if ( Last(vi)>0 ) then
                    Next(Last(vi)) = Next(vi)
                else
                    Head(-Last(vi)) = Next(vi)
                endif
                if ( Next(vi)>0 ) Last(Next(vi)) = Last(vi)
            endif
            !
            !------remove inactive items from element list of vi
            ls = vi
            do
                s = ls
                ls = L(s)
                if ( ls==0 ) then
                    !
                    !------if vi is interior vertex, then remove from list and eliminate
                    lvi = L(vi)
                    if ( lvi/=0 ) then
                        !
                        !------else ...
                        !--------classify vertex vi
                        if ( L(lvi)/=0 ) then
                            !
                            !----------else mark vi to compute degree
                            Last(vi) = -Ek
                        else
                            evi = V(lvi)
                            if ( Next(evi)>=0 ) then
                                Last(vi) = -Ek
                            elseif ( Mark(evi)<0 ) then
                                !
                                !----------else if vi is duplicate vertex, then mark as such and adjust
                                !----------overlap count for corresponding element
                                Last(vi) = 0
                                Mark(evi) = Mark(evi) - 1
                            else
                                !
                                !----------if vi is prototype vertex, then mark as such, initialize
                                !----------overlap count for corresponding element, and move vi to end
                                !----------of boundary list
                                Last(vi) = evi
                                Mark(evi) = -1
                                L(Tail) = li
                                Tail = li
                                L(i) = L(li)
                                li = i
                            endif
                        endif
                        !
                        !--------insert ek in element list of vi
                        if (free > 0) then
                            V(free) = Ek
                            L(free) = L(vi)
                            L(vi) = free
                        else
                            stop '*mdp* is uninitialized but being used'
                        endif
                    else
                        L(i) = L(li)
                        li = i

                        K = K + 1
                        Next(vi) = -K
                        Last(Ek) = Last(Ek) - 1
                    endif
                    exit
                else
                    es = V(ls)
                    if ( Mark(es)>=tag ) then
                        free = ls
                        L(s) = L(ls)
                        ls = s
                    endif
                endif
            enddo
        enddo
    endif
    !
    !----terminate boundary list
    L(Tail) = 0

end subroutine mdp

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!  mdu -- update degrees of uneliminated vertices in ek
!!
!-----------------------------------------------------------------------
recursive subroutine mdu(Ek,Dmin,V,L,Head,Last,Next,Mark)
    !
    integer,intent(in)    :: Ek
    integer,intent(inout) :: Dmin
    integer,intent(in)    :: V(*)
    integer,intent(in)    :: L(*)
    integer,intent(inout) :: Head(*)
    integer,intent(inout) :: Last(*)
    integer,intent(inout) :: Next(*)
    integer,intent(inout) :: Mark(*)

    integer :: b, blp, blpmax, dvi, evi, i, ilp, ilpmax, s, tag, vb, vi
    integer :: vs   !! a vertex, or the element it has become (formerly also ES, an EQUIVALENCE alias)

    !
    !----initialize tag
    tag = Mark(Ek) - Last(Ek)
    !
    !----for each vertex vi in ek
    i = Ek
    ilpmax = Last(Ek)
    if ( ilpmax>0 ) then
        MAIN: do ilp = 1, ilpmax
            i = L(i)
            vi = V(i)
            if ( Last(vi)<0 ) then
                !
                !------if vi neither prototype nor duplicate vertex, then merge elements
                !------to compute degree
                tag = tag + 1
                dvi = Last(Ek)
                !
                !--------for each vertex/element vs/es in element list of vi
                s = L(vi)
                do
                    s = L(s)
                    if ( s==0 ) exit
                    vs = V(s)
                    if ( Next(vs)>=0 ) then
                        !
                        !----------if vs is uneliminated vertex, then tag and adjust degree
                        Mark(vs) = tag
                        dvi = dvi + 1
                        !
                        !----------if es is active element, then expand
                        !------------check for outmatched vertex
                    elseif ( Mark(vs)<0 ) then
                        !
                        !------else if vi is outmatched vertex, then adjust overlaps but do not
                        !------compute degree
                        Last(vi) = 0
                        Mark(vs) = Mark(vs) - 1
                        do
                            s = L(s)
                            if ( s==0 ) cycle MAIN
                            vs = V(s)
                            if ( Mark(vs)<0 ) Mark(vs) = Mark(vs) - 1
                        enddo
                    else
                        !
                        !------------for each vertex vb in es
                        b = vs
                        blpmax = Last(vs)
                        do blp = 1, blpmax
                            b = L(b)
                            vb = V(b)
                            !
                            !--------------if vb is untagged, then tag and adjust degree
                            if ( Mark(vb)<tag ) then
                                Mark(vb) = tag
                                dvi = dvi + 1
                            endif
                            !
                        enddo
                    endif
                enddo
            elseif ( Last(vi)==0 ) then
                cycle
            else
                !
                !------else if vi is prototype vertex, then calculate degree by
                !------inclusion/exclusion and reset overlap count
                evi = Last(vi)
                dvi = Last(Ek) + Last(evi) + Mark(evi)
                Mark(evi) = 0
            endif
            !
            !------insert vi in appropriate degree list
            Next(vi) = Head(dvi)
            Head(dvi) = vi
            Last(vi) = -dvi
            if ( Next(vi)>0 ) Last(Next(vi)) = vi
            if ( dvi<Dmin ) Dmin = dvi
            !
        enddo MAIN
    endif

end subroutine mdu

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!! nnfc(3f) - [M_odepack] numerical LDU-factorization of sparse nonsymmetric matrix
!!
!!### DESCRIPTION
!!   numerical ldu-factorization of sparse nonsymmetric matrix and
!!   solution of system of linear equations (compressed pointer
!!   storage)
!!```text
!!       input variables..  n, r, c, ic, ia, ja, a, b,
!!                          il, jl, ijl, lmax, iu, ju, iju, umax
!!       output variables.. z, l, d, u, flag
!!```
!!       parameters used internally..
!!```text
!! nia   - irl,  - vectors used to find the rows of  l.  at the kth step
!! nia   - jrl       of the factorization,  jrl(k)  points to the head
!!       -           of a linked list in  jrl  of column indices j
!!       -           such j .lt. k and  l(k,j)  is nonzero.  zero
!!       -           indicates the end of the list.  irl(j)  (j.lt.k)
!!       -           points to the smallest i such that i .ge. k and
!!       -           l(i,j)  is nonzero.
!!       -           size of each = n.
!! fia   - row   - holds intermediate values in calculation of  u and l.
!!       -           size = n.
!! fia   - tmp   - holds new right-hand side  b*  for solution of the
!!       -           equation ux = b*.
!!       -           size = n.
!!```
!!
!!### internal variables..
!!
!!    jmin, jmax - indices of the first and last positions in a row to
!!      be examined.
!!
!!    sum - used in calculating  tmp.
!!
!-----------------------------------------------------------------------
recursive subroutine nnfc(N,R,C,Ic,Ia,Ja,A,Z,B,Lmax,Il,Jl,Ijl,L,D,Umax,Iu,Ju,Iju,U,Row,Tmp,Irl,Jrl,Flag)
    !
    !      real  a(*), l(*), d(*), u(*), z(*), b(*), row(*)
    !      real tmp(*), lki, sum, dk
    integer , intent(in) :: N
    integer , intent(in) , dimension(*) :: R
    integer , intent(in) , dimension(*) :: C
    integer , intent(in) , dimension(*) :: Ic
    integer , intent(in) , dimension(*) :: Ia
    integer , intent(in) , dimension(*) :: Ja
    real(wp) , intent(in) , dimension(*) :: A
    real(wp) , intent(out) , dimension(*) :: Z
    real(wp) , intent(in) , dimension(*) :: B
    integer , intent(in) :: Lmax
    integer , intent(in) , dimension(*) :: Il
    integer , intent(in) , dimension(*) :: Jl
    integer , intent(in) , dimension(*) :: Ijl
    real(wp) , intent(out) , dimension(*) :: L
    real(wp) , intent(out) , dimension(*) :: D
    integer , intent(in) :: Umax
    integer , intent(in) , dimension(*) :: Iu
    integer , intent(in) , dimension(*) :: Ju
    integer , intent(in) , dimension(*) :: Iju
    real(wp) , intent(inout) , dimension(*) :: U
    real(wp) , intent(inout) , dimension(*) :: Row
    real(wp) , intent(inout) , dimension(*) :: Tmp
    integer , intent(inout) , dimension(*) :: Irl
    integer , intent(inout) , dimension(*) :: Jrl
    integer , intent(out) :: Flag
    !
    real(wp) :: dk , lki , sum
    integer :: i , i1 , i2 , ijlb , j , jmax , jmin , k , mu , rk
       !
       !   ******  initialize pointers and test storage  ***********************
    if ( Il(N+1)-1>Lmax ) then
        !
        !  ** error.. insufficient storage for l
        Flag = 4*N + 1
        return
    elseif ( Iu(N+1)-1>Umax ) then
        !  ** error.. insufficient storage for u
        Flag = 7*N + 1
        return
    else
        do k = 1 , N
            Irl(k) = Il(k)
            Jrl(k) = 0
        enddo
        !
        !   ******  for each row  ***********************************************
        do k = 1 , N
            !   ******  reverse jrl and zero row where kth row of l will fill in  ***
            Row(k) = 0
            i1 = 0
            if ( Jrl(k)/=0 ) then
                i = Jrl(k)
                do
                    i2 = Jrl(i)
                    Jrl(i) = i1
                    i1 = i
                    Row(i) = 0
                    i = i2
                    if ( i==0 ) exit
                enddo
            endif
            !   ******  set row to zero where u will fill in  ***********************
            jmin = Iju(k)
            jmax = jmin + Iu(k+1) - Iu(k) - 1
            if ( jmin<=jmax ) then
                do j = jmin , jmax
                    Row(Ju(j)) = 0
                enddo
            endif
            !   ******  place kth row of a in row  **********************************
            rk = R(k)
            jmin = Ia(rk)
            jmax = Ia(rk+1) - 1
            do j = jmin , jmax
                Row(Ic(Ja(j))) = A(j)
            enddo
            !   ******  initialize sum, and link through jrl  ***********************
            sum = B(rk)
            i = i1
            if ( i/=0 ) then
                !   ******  assign the kth row of l and adjust row, sum  ****************
                do
                    lki = -Row(i)
                    !   ******  if l is not required, then comment out the following line  **
                    L(Irl(i)) = -lki
                    sum = sum + lki*Tmp(i)
                    jmin = Iu(i)
                    jmax = Iu(i+1) - 1
                    if ( jmin<=jmax ) then
                        mu = Iju(i) - jmin
                        do j = jmin , jmax
                            Row(Ju(mu+j)) = Row(Ju(mu+j)) + lki*U(j)
                        enddo
                    endif
                    i = Jrl(i)
                    if ( i==0 ) exit
                enddo
            endif
            !   ******  assign kth row of u and diagonal d, set tmp(k)  *************
            if ( Row(k)==0.0_wp ) then
                !  ** error.. zero pivot
                Flag = 8*N + k
                return
            else
                dk = 1.0_wp/Row(k)
                D(k) = dk
                Tmp(k) = sum*dk
                if ( k==N ) cycle
                jmin = Iu(k)
                jmax = Iu(k+1) - 1
                if ( jmin<=jmax ) then
                    mu = Iju(k) - jmin
                    do j = jmin , jmax
                        U(j) = Row(Ju(mu+j))*dk
                    enddo
                endif
                !
                !   ******  update irl and jrl, keeping jrl in decreasing order  ********
                i = i1
                if ( i/=0 ) then
                    do
                        Irl(i) = Irl(i) + 1
                        i1 = Jrl(i)
                        if ( Irl(i)<Il(i+1) ) then
                            ijlb = Irl(i) - Il(i) + Ijl(i)
                            j = Jl(ijlb)
                            do while ( i<=Jrl(j) )
                                j = Jrl(j)
                            enddo
                            Jrl(i) = Jrl(j)
                            Jrl(j) = i
                        endif
                        i = i1
                        if ( i==0 ) exit
                    enddo
                endif
            endif
            if ( Irl(k)<Il(k+1) ) then
                j = Jl(Ijl(k))
                Jrl(k) = Jrl(j)
                Jrl(j) = k
            endif
        enddo
        !
        !   ******  solve  ux = tmp  by back substitution  **********************
        k = N
        do i = 1 , N
            sum = Tmp(k)
            jmin = Iu(k)
            jmax = Iu(k+1) - 1
            if ( jmin<=jmax ) then
                mu = Iju(k) - jmin
                do j = jmin , jmax
                    sum = sum - U(j)*Tmp(Ju(mu+j))
                enddo
            endif
            Tmp(k) = sum
            Z(C(k)) = sum
            k = k - 1
        enddo
        Flag = 0
    endif
end subroutine nnfc

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!###  subroutine nnsc
!!###  numerical solution of sparse nonsymmetric system of linear
!!     equations given ldu-factorization (compressed pointer storage)
!!
!!
!!       input variables..  n, r, c, il, jl, ijl, l, d, iu, ju, iju, u, b
!!       output variables.. z
!!
!!       parameters used internally..
!!```text
!! fia   - tmp   - temporary vector which gets result of solving  ly = b.
!!       -           size = n.
!!```
!!
!!### internal variables..
!!    jmin, jmax - indices of the first and last positions in a row of
!!      u or l  to be used.
!!
!-----------------------------------------------------------------------
recursive subroutine nnsc(N,R,C,Il,Jl,Ijl,L,D,Iu,Ju,Iju,U,Z,B,Tmp)
    !
    !      real l(*), d(*), u(*), b(*), z(*), tmp(*), tmpk, sum
    integer , intent(in) :: N
    integer , intent(in) , dimension(*) :: R
    integer , intent(in) , dimension(*) :: C
    integer , intent(in) , dimension(*) :: Il
    integer , intent(in) , dimension(*) :: Jl
    integer , intent(in) , dimension(*) :: Ijl
    real(wp) , intent(in) , dimension(*) :: L
    real(wp) , intent(in) , dimension(*) :: D
    integer , intent(in) , dimension(*) :: Iu
    integer , intent(in) , dimension(*) :: Ju
    integer , intent(in) , dimension(*) :: Iju
    real(wp) , intent(in) , dimension(*) :: U
    real(wp) , intent(out) , dimension(*) :: Z
    real(wp) , intent(in) , dimension(*) :: B
    real(wp) , intent(inout) , dimension(*) :: Tmp
    !
    integer :: i , j , jmax , jmin , k , ml , mu
    real(wp) :: sum , tmpk
       !
       !   ******  set tmp to reordered b  *************************************
    do k = 1 , N
        Tmp(k) = B(R(k))
    enddo
    !   ******  solve  ly = b  by forward substitution  *********************
    do k = 1 , N
        jmin = Il(k)
        jmax = Il(k+1) - 1
        tmpk = -D(k)*Tmp(k)
        Tmp(k) = -tmpk
        if ( jmin<=jmax ) then
            ml = Ijl(k) - jmin
            do j = jmin , jmax
                Tmp(Jl(ml+j)) = Tmp(Jl(ml+j)) + tmpk*L(j)
            enddo
        endif
    enddo
    !   ******  solve  ux = y  by back substitution  ************************
    k = N
    do i = 1 , N
        sum = -Tmp(k)
        jmin = Iu(k)
        jmax = Iu(k+1) - 1
        if ( jmin<=jmax ) then
            mu = Iju(k) - jmin
            do j = jmin , jmax
                sum = sum + U(j)*Tmp(Ju(mu+j))
            enddo
        endif
        Tmp(k) = -sum
        Z(C(k)) = -sum
        k = k - 1
    enddo
end subroutine nnsc

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!###  subroutine nntc
!!### DESCRIPTION
!!   numeric solution of the transpose of a sparse nonsymmetric system
!!   of linear equations given lu-factorization (compressed pointer
!!   storage)
!!
!!
!!       input variables..  n, r, c, il, jl, ijl, l, d, iu, ju, iju, u, b
!!       output variables.. z
!!
!!       parameters used internally..
!!```text
!! fia   - tmp   - temporary vector which gets result of solving ut y = b
!!       -           size = n.
!!```
!!
!!  internal variables..
!!    jmin, jmax - indices of the first and last positions in a row of
!!      u or l  to be used.
!!
!-----------------------------------------------------------------------
recursive subroutine nntc(N,R,C,Il,Jl,Ijl,L,D,Iu,Ju,Iju,U,Z,B,Tmp)
    !
    !      real l(*), d(*), u(*), b(*), z(*), tmp(*), tmpk,sum
    integer , intent(in) :: N
    integer , intent(in) , dimension(*) :: R
    integer , intent(in) , dimension(*) :: C
    integer , intent(in) , dimension(*) :: Il
    integer , intent(in) , dimension(*) :: Jl
    integer , intent(in) , dimension(*) :: Ijl
    real(wp) , intent(in) , dimension(*) :: L
    real(wp) , intent(in) , dimension(*) :: D
    integer , intent(in) , dimension(*) :: Iu
    integer , intent(in) , dimension(*) :: Ju
    integer , intent(in) , dimension(*) :: Iju
    real(wp) , intent(in) , dimension(*) :: U
    real(wp) , intent(out) , dimension(*) :: Z
    real(wp) , intent(in) , dimension(*) :: B
    real(wp) , intent(inout) , dimension(*) :: Tmp
    !
    integer :: i , j , jmax , jmin , k , ml , mu
    real(wp) :: sum , tmpk
       !
       !   ******  set tmp to reordered b  *************************************
    do k = 1 , N
        Tmp(k) = B(C(k))
    enddo
    !   ******  solve  ut y = b  by forward substitution  *******************
    do k = 1 , N
        jmin = Iu(k)
        jmax = Iu(k+1) - 1
        tmpk = -Tmp(k)
        if ( jmin<=jmax ) then
            mu = Iju(k) - jmin
            do j = jmin , jmax
                Tmp(Ju(mu+j)) = Tmp(Ju(mu+j)) + tmpk*U(j)
            enddo
        endif
    enddo
    !   ******  solve  lt x = y  by back substitution  **********************
    k = N
    do i = 1 , N
        sum = -Tmp(k)
        jmin = Il(k)
        jmax = Il(k+1) - 1
        if ( jmin<=jmax ) then
            ml = Ijl(k) - jmin
            do j = jmin , jmax
                sum = sum + L(j)*Tmp(Jl(ml+j))
            enddo
        endif
        Tmp(k) = -sum*D(k)
        Z(R(k)) = Tmp(k)
        k = k - 1
    enddo
end subroutine nntc

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!
!!               yale sparse matrix package - nonsymmetric codes
!!                    solving the system of equations mx = b
!!
!!### i.   calling sequences
!!
!!         the coefficient matrix can be processed by an ordering routine
!!    (e.g., to reduce fillin or ensure numerical stability) before using
!!    the remaining subroutines.  if no reordering is done, then set
!!    r(i) = c(i) = ic(i) = i  for i=1,...,n.  if an ordering subroutine
!!    is used, then nroc should be used to reorder the coefficient matrix
!!
!!### the calling sequence is --
!!```text
!!        (       (matrix ordering))
!!        (nroc   (matrix reordering))
!!         nsfc   (symbolic factorization to determine where fillin will
!!                  occur during numeric factorization)
!!         nnfc   (numeric factorization into product ldu of unit lower
!!                  triangular matrix l, diagonal matrix d, and unit
!!                  upper triangular matrix u, and solution of linear
!!                  system)
!!         nnsc   (solution of linear system for additional right-hand
!!                  side using ldu factorization from nnfc)
!!```
!!    (if only one system of equations is to be solved, then the
!!    subroutine trk should be used.)
!!
!!### ii.  storage of sparse matrices
!!         the nonzero entries of the coefficient matrix m are stored
!!
!!    row-by-row in the array a.  to identify the individual nonzero
!!    entries in each row, we need to know in which column each entry
!!    lies.  the column indices which correspond to the nonzero entries
!!    of m are stored in the array ja.  i.e., if  a(k) = m(i,j),  then
!!    ja(k) = j.  in addition, we need to know where each row starts and
!!    how long it is.  the index positions in ja and a where the rows of
!!    m begin are stored in the array ia.  i.e., if m(i,j) is the first
!!    (leftmost) entry in the i-th row and  a(k) = m(i,j),  then
!!    ia(i) = k.  moreover, the index in ja and a of the first location
!!    following the last element in the last row is stored in ia(n+1).
!!    thus, the number of entries in the i-th row is given by
!!    ia(i+1) - ia(i),  the nonzero entries of the i-th row are stored
!!    consecutively in
!!
!!            a(ia(i)),  a(ia(i)+1),  ..., a(ia(i+1)-1),
!!
!!    and the corresponding column indices are stored consecutively in
!!
!!            ja(ia(i)), ja(ia(i)+1), ..., ja(ia(i+1)-1).
!!
!!    for example, the 5 by 5 matrix
!!```text
!!                ( 1. 0. 2. 0. 0.)
!!                ( 0. 3. 0. 0. 0.)
!!            m = ( 0. 4. 5. 6. 0.)
!!                ( 0. 0. 0. 7. 0.)
!!                ( 0. 0. 0. 8. 9.)
!!```
!!    would be stored as
!!```text
!!               - 1  2  3  4  5  6  7  8  9
!!            ---+--------------------------
!!            ia - 1  3  4  7  8 10
!!            ja - 1  3  2  2  3  4  4  4  5
!!             a - 1. 2. 3. 4. 5. 6. 7. 8. 9.         .
!!```
!!
!!         the strict upper (lower) triangular portion of the matrix
!!    u (l) is stored in a similar fashion using the arrays  iu, ju, u
!!    (il, jl, l)  except that an additional array iju (ijl) is used to
!!    compress storage of ju (jl) by allowing some sequences of column
!!    (row) indices to used for more than one row (column)  (n.b., l is
!!    stored by columns).  iju(k) (ijl(k)) points to the starting
!!    location in ju (jl) of entries for the kth row (column).
!!    compression in ju (jl) occurs in two ways.  first, if a row
!!    (column) i was merged into the current row (column) k, and the
!!    number of elements merged in from (the tail portion of) row
!!    (column) i is the same as the final length of row (column) k, then
!!    the kth row (column) and the tail of row (column) i are identical
!!    and iju(k) (ijl(k)) points to the start of the tail.  second, if
!!    some tail portion of the (k-1)st row (column) is identical to the
!!    head of the kth row (column), then iju(k) (ijl(k)) points to the
!!    start of that tail portion.  for example, the nonzero structure of
!!    the strict upper triangular part of the matrix
!!```text
!!            d 0 x x x
!!            0 d 0 x x
!!            0 0 d x 0
!!            0 0 0 d x
!!            0 0 0 0 d
!!```
!!    would be represented as
!!```text
!!                - 1 2 3 4 5 6
!!            ----+------------
!!             iu - 1 4 6 7 8 8
!!             ju - 3 4 5 4
!!            iju - 1 2 4 3           .
!!```
!!    the diagonal entries of l and u are assumed to be equal to one and
!!    are not stored.  the array d contains the reciprocals of the
!!    diagonal entries of the matrix d.
!!
!!### iii. additional storage savings
!!         in nsfc, r and ic can be the same array in the calling
!!    sequence if no reordering of the coefficient matrix has been done.
!!
!!         in nnfc, r, c, and ic can all be the same array if no
!!    reordering has been done.  if only the rows have been reordered,
!!    then c and ic can be the same array.  if the row and column
!!    orderings are the same, then r and c can be the same array.  z and
!!    row can be the same array.
!!
!!         in nnsc or nntc, r and c can be the same array if no
!!    reordering has been done or if the row and column orderings are the
!!    same.  z and b can be the same array.  however, then b will be
!!    destroyed.
!!
!!### iv.  parameters
!!         following is a list of parameters to the programs.  names are
!!    uniform among the various subroutines.  class abbreviations are --
!!```text
!!       n - integer variable
!!       f - real variable
!!       v - supplies a value to a subroutine
!!       r - returns a result from a subroutine
!!       i - used internally by a subroutine
!!       a - array
!!
!! class - parameter
!! ------+----------
!! fva   - a     - nonzero entries of the coefficient matrix m, stored
!!       -           by rows.
!!       -           size = number of nonzero entries in m.
!! fva   - b     - right-hand side b.
!!       -           size = n.
!! nva   - c     - ordering of the columns of m.
!!       -           size = n.
!! fvra  - d     - reciprocals of the diagonal entries of the matrix d.
!!       -           size = n.
!! nr    - flag  - error flag.  values and their meanings are --
!!       -            0     no errors detected
!!       -            n+k   null row in a  --  row = k
!!       -           2n+k   duplicate entry in a  --  row = k
!!       -           3n+k   insufficient storage for jl  --  row = k
!!       -           4n+1   insufficient storage for l
!!       -           5n+k   null pivot  --  row = k
!!       -           6n+k   insufficient storage for ju  --  row = k
!!       -           7n+1   insufficient storage for u
!!       -           8n+k   zero pivot  --  row = k
!! nva   - ia    - pointers to delimit the rows of a.
!!       -           size = n+1.
!! nvra  - ijl   - pointers to the first element in each column in jl,
!!       -           used to compress storage in jl.
!!       -           size = n.
!! nvra  - iju   - pointers to the first element in each row in ju, used
!!       -           to compress storage in ju.
!!       -           size = n.
!! nvra  - il    - pointers to delimit the columns of l.
!!       -           size = n+1.
!! nvra  - iu    - pointers to delimit the rows of u.
!!       -           size = n+1.
!! nva   - ja    - column numbers corresponding to the elements of a.
!!       -           size = size of a.
!! nvra  - jl    - row numbers corresponding to the elements of l.
!!       -           size = jlmax.
!! nv    - jlmax - declared dimension of jl.  jlmax must be larger than
!!       -           the number of nonzeros in the strict lower triangle
!!       -           of m plus fillin minus compression.
!! nvra  - ju    - column numbers corresponding to the elements of u.
!!       -           size = jumax.
!! nv    - jumax - declared dimension of ju.  jumax must be larger than
!!       -           the number of nonzeros in the strict upper triangle
!!       -           of m plus fillin minus compression.
!! fvra  - l     - nonzero entries in the strict lower triangular portion
!!       -           of the matrix l, stored by columns.
!!       -           size = lmax.
!! nv    - lmax  - declared dimension of l.  lmax must be larger than
!!       -           the number of nonzeros in the strict lower triangle
!!       -           of m plus fillin  (il(n+1)-1 after nsfc).
!! nv    - n     - number of variables/equations.
!! nva   - r     - ordering of the rows of m.
!!       -           size = n.
!! fvra  - u     - nonzero entries in the strict upper triangular portion
!!       -           of the matrix u, stored by rows.
!!       -           size = umax.
!! nv    - umax  - declared dimension of u.  umax must be larger than
!!       -           the number of nonzeros in the strict upper triangle
!!       -           of m plus fillin  (iu(n+1)-1 after nsfc).
!! fra   - z     - solution x.
!!       -           size = n.
!!
!!```
!!       ----------------------------------------------------------------
!!
!!###  subroutine nroc
!!###  reorders rows of a, leaving row order unchanged
!!
!!
!!       input parameters.. n, ic, ia, ja, a
!!       output parameters.. ja, a, flag
!!
!!       parameters used internally..
!! nia   - p     - at the kth step, p is a linked list of the reordered
!!       -           column indices of the kth row of a.  p(n+1) points
!!       -           to the first entry in the list.
!!       -           size = n+1.
!! nia   - jar   - at the kth step,jar contains the elements of the
!!       -           reordered column indices of a.
!!       -           size = n.
!! fia   - ar    - at the kth step, ar contains the elements of the
!!       -           reordered row of a.
!!       -           size = n.
!!
!-----------------------------------------------------------------------
recursive subroutine nroc(N,Ic,Ia,Ja,A,Jar,Ar,P,Flag)
    !
    !      real  a(*), ar(*)
    integer , intent(in) :: N
    integer , intent(in) , dimension(*) :: Ic
    integer , intent(in) , dimension(*) :: Ia
    integer , intent(inout) , dimension(*) :: Ja
    real(wp) , intent(inout) , dimension(*) :: A
    integer , intent(inout) , dimension(*) :: Jar
    real(wp) , intent(inout) , dimension(*) :: Ar
    integer , intent(inout) , dimension(*) :: P
    integer , intent(out) :: Flag
    !
    integer :: i , j , jmax , jmin , k , newj
       !
       !   ******  for each nonempty row  *******************************
    do k = 1 , N
        jmin = Ia(k)
        jmax = Ia(k+1) - 1
        if ( jmin<=jmax ) then
            P(N+1) = N + 1
            !   ******  insert each element in the list  *********************
            do j = jmin , jmax
                newj = Ic(Ja(j))
                i = N + 1
                do while ( P(i)<newj )
                    i = P(i)
                enddo
                if ( P(i)==newj ) then
                    !
                    !  ** error.. duplicate entry in a
                    Flag = N + k
                    return
                else
                    P(newj) = P(i)
                    P(i) = newj
                    Jar(newj) = Ja(j)
                    Ar(newj) = A(j)
                endif
            enddo
            !   ******  replace old row in ja and a  *************************
            i = N + 1
            do j = jmin , jmax
                i = P(i)
                Ja(j) = Jar(i)
                A(j) = Ar(i)
            enddo
        endif
    enddo
    Flag = 0
end subroutine nroc

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!###  subroutine nsfc
!!
!!###  symbolic ldu-factorization of nonsymmetric sparse matrix
!!      (compressed pointer storage)
!!
!!
!!       input variables.. n, r, ic, ia, ja, jlmax, jumax.

!!       output variables.. il, jl, ijl, iu, ju, iju, flag.
!!
!!       parameters used internally..
!!```text
!! nia   - q     - suppose  m*  is the result of reordering  m.  if
!!       -           processing of the ith row of  m*  (hence the ith
!!       -           row of  u) is being done,  q(j)  is initially
!!       -           nonzero if  m*(i,j) is nonzero (j.ge.i).  since
!!       -           values need not be stored, each entry points to the
!!       -           next nonzero and  q(n+1)  points to the first.  n+1
!!       -           indicates the end of the list.  for example, if n=9
!!       -           and the 5th row of  m*  is
!!       -              0 x x 0 x 0 0 x 0
!!       -           then  q  will initially be
!!       -              a a a a 8 a a 10 5           (a - arbitrary).
!!       -           as the algorithm proceeds, other elements of  q
!!       -           are inserted in the list because of fillin.
!!       -           q  is used in an analogous manner to compute the
!!       -           ith column of  l.
!!       -           size = n+1.
!! nia   - ira,  - vectors used to find the columns of  m.  at the kth
!! nia   - jra,      step of the factorization,  irac(k)  points to the
!! nia   - irac      head of a linked list in  jra  of row indices i
!!       -           such that i .ge. k and  m(i,k)  is nonzero.  zero
!!       -           indicates the end of the list.  ira(i)  (i.ge.k)
!!       -           points to the smallest j such that j .ge. k and
!!       -           m(i,j)  is nonzero.
!!       -           size of each = n.
!! nia   - irl,  - vectors used to find the rows of  l.  at the kth step
!! nia   - jrl       of the factorization,  jrl(k)  points to the head
!!       -           of a linked list in  jrl  of column indices j
!!       -           such j .lt. k and  l(k,j)  is nonzero.  zero
!!       -           indicates the end of the list.  irl(j)  (j.lt.k)
!!       -           points to the smallest i such that i .ge. k and
!!       -           l(i,j)  is nonzero.
!!       -           size of each = n.
!! nia   - iru,  - vectors used in a manner analogous to  irl and jrl
!! nia   - jru       to find the columns of  u.
!!       -           size of each = n.
!!```
!!
!!### internal variables..
!!
!!```text
!!    jlptr - points to the last position used in  jl.
!!    juptr - points to the last position used in  ju.
!!    jmin,jmax - are the indices in  a or u  of the first and last
!!                elements to be examined in a given row.
!!                for example,  jmin=ia(k), jmax=ia(k+1)-1.
!!```
!!
!-----------------------------------------------------------------------
recursive subroutine nsfc(N,R,Ic,Ia,Ja,Jlmax,Il,Jl,Ijl,Jumax,Iu,Ju,Iju,Q,Ira,Jra,Irac,Irl,Jrl,Iru,Jru,Flag)
    !
    integer,intent(in)    :: N
    integer,intent(inout) :: R(*)
    integer,intent(in)    :: Ic(*)
    integer,intent(in)    :: Ia(*)
    integer,intent(in)    :: Ja(*)
    integer,intent(in)    :: Jlmax
    integer,intent(inout) :: Il(*)
    integer,intent(inout) :: Jl(*)
    integer,intent(inout) :: Ijl(*)
    integer,intent(in)    :: Jumax
    integer,intent(inout) :: Iu(*)
    integer,intent(inout) :: Ju(*)
    integer,intent(inout) :: Iju(*)
    integer,intent(inout) :: Q(*)
    integer,intent(inout) :: Ira(*)
    integer,intent(inout) :: Jra(*)
    integer,intent(inout) :: Irac(*)
    integer,intent(inout) :: Irl(*)
    integer,intent(inout) :: Jrl(*)
    integer,intent(inout) :: Iru(*)
    integer,intent(inout) :: Jru(*)
    integer,intent(out)   :: Flag
    !
    integer :: cend, i, i1, iak, irai, irll, irul, j, jaiak, jairai, jlmin, jlptr, jmax, jmin, jtmp, jumin, juptr, k, &
             & lasti, lastid, long, luk, m, np1, qm, rend, rk, vj
       !
       !   ******  initialize pointers  ****************************************
    np1 = N + 1
    jlmin = 1
    jlptr = 0
    Il(1) = 1
    jumin = 1
    juptr = 0
    Iu(1) = 1
    do k = 1, N
        Irac(k) = 0
        Jra(k) = 0
        Jrl(k) = 0
        Jru(k) = 0
    enddo
    !   ******  initialize column pointers for a  ***************************
    do k = 1, N
        rk = R(k)
        iak = Ia(rk)
        if ( iak>=Ia(rk+1) ) then
            !
            !  ** error.. null row in a
            Flag = N + rk
            return
        else
            jaiak = Ic(Ja(iak))
            if ( jaiak>k ) then
                !  ** error.. null pivot
                Flag = 5*N + k
                return
            endif
            Jra(k) = Irac(jaiak)
            Irac(jaiak) = k
            Ira(k) = iak
        endif
    enddo
    !
    !   ******  for each column of l and row of u  **************************
    ALL: do k = 1, N
        !
        !   ******  initialize q for computing kth column of l  *****************
        Q(np1) = np1
        luk = -1
        !   ******  by filling in kth column of a  ******************************
        vj = Irac(k)
        if ( vj/=0 ) then
            qm = np1
            do
                m = qm
                qm = Q(m)
                if ( qm>=vj ) then
                    if ( qm==vj ) then
                        !  ** error.. duplicate entry in a
                        Flag = 2*N + rk
                        return
                    endif
                    luk = luk + 1
                    Q(m) = vj
                    Q(vj) = qm
                    vj = Jra(vj)
                    if ( vj==0 ) exit
                    qm = np1
                endif
            enddo
        endif
        !   ******  link through jru  *******************************************
        lastid = 0
        lasti = 0
        Ijl(k) = jlptr
        i = k
        LOOP: do
            i = Jru(i)
            if ( i==0 ) then
                !   ******  lasti is the longest column merged into the kth  ************
                !   ******  see if it equals the entire kth column  *********************
                qm = Q(np1)
                if ( qm/=k ) then
                    !  ** error.. null pivot
                    Flag = 5*N + k
                    return
                endif
                LUKZ: if ( luk/=0 ) then
                    if ( lastid/=luk ) then
                        !   ******  if not, see if kth column can overlap the previous one  *****
                        KTHCOL: if ( jlmin<=jlptr ) then
                            qm = Q(qm)
                            do j = jlmin, jlptr
                                if ( Jl(j)<qm ) cycle
                                if ( Jl(j)==qm ) then
                                    Ijl(k) = j
                                    do i = j, jlptr
                                        if ( Jl(i)/=qm ) exit KTHCOL
                                        qm = Q(qm)
                                        if ( qm>N ) exit LUKZ
                                    enddo
                                    jlptr = j - 1
                                endif
                                exit
                            enddo
                        endif KTHCOL
                        !   ******  move column indices from q to jl, update vectors  ***********
                        jlmin = jlptr + 1
                        Ijl(k) = jlmin
                        if ( luk/=0 ) then
                            jlptr = jlptr + luk
                            if ( jlptr>Jlmax ) then
                                !  ** error.. insufficient storage for jl
                                Flag = 3*N + k
                                return
                            else
                                qm = Q(np1)
                                do j = jlmin, jlptr
                                    qm = Q(qm)
                                    Jl(j) = qm
                                enddo
                            endif
                        endif
                    else
                        !   ******  if so, jl can be compressed  ********************************
                        irll = Irl(lasti)
                        Ijl(k) = irll + 1
                        if ( Jl(irll)/=k ) Ijl(k) = Ijl(k) - 1
                    endif
                endif LUKZ
                Irl(k) = Ijl(k)
                Il(k+1) = Il(k) + luk
                !
                !   ******  initialize q for computing kth row of u  ********************
                Q(np1) = np1
                luk = -1
                !   ******  by filling in kth row of reordered a  ***********************
                rk = R(k)
                jmin = Ira(k)
                jmax = Ia(rk+1) - 1
                if ( jmin<=jmax ) then
                    do j = jmin, jmax
                        vj = Ic(Ja(j))
                        qm = np1
                        do
                            m = qm
                            qm = Q(m)
                            if ( qm>=vj ) then
                                if ( qm==vj ) then
                                    !  ** error.. duplicate entry in a
                                    Flag = 2*N + rk
                                    return
                                endif
                                luk = luk + 1
                                Q(m) = vj
                                Q(vj) = qm
                                exit
                            endif
                        enddo
                    enddo
                endif
                !   ******  link through jrl,  ******************************************
                lastid = 0
                lasti = 0
                Iju(k) = juptr
                i = k
                i1 = Jrl(k)
                do
                    i = i1
                    if ( i==0 ) then
                        !   ******  update jrl(k) and irl(k)  ***********************************
                        if ( Il(k+1)>Il(k) ) then
                            j = Jl(Irl(k))
                            Jrl(k) = Jrl(j)
                            Jrl(j) = k
                        endif
                        !   ******  lasti is the longest row merged into the kth  ***************
                        !   ******  see if it equals the entire kth row  ************************
                        qm = Q(np1)
                        if ( qm/=k ) then
                            !  ** error.. null pivot
                            Flag = 5*N + k
                            return
                        endif
                        LUKY: if ( luk/=0 ) then
                            if ( lastid/=luk ) then
                                !   ******  if not, see if kth row can overlap the previous one  ********
                                KTHROW: if ( jumin<=juptr ) then
                                    qm = Q(qm)
                                    do j = jumin, juptr
                                        if ( Ju(j)<qm ) cycle
                                        if ( Ju(j)==qm ) then
                                            Iju(k) = j
                                            do i = j, juptr
                                                if ( Ju(i)/=qm ) exit KTHROW
                                                qm = Q(qm)
                                                if ( qm>N ) exit LUKY
                                            enddo
                                            juptr = j - 1
                                        endif
                                        exit
                                    enddo
                                endif KTHROW
                                !   ******  move row indices from q to ju, update vectors  **************
                                jumin = juptr + 1
                                Iju(k) = jumin
                                if ( luk/=0 ) then
                                    juptr = juptr + luk
                                    if ( juptr>Jumax ) then
                                        !  ** error.. insufficient storage for ju
                                        Flag = 6*N + k
                                        return
                                    else
                                        qm = Q(np1)
                                        do j = jumin, juptr
                                            qm = Q(qm)
                                            Ju(j) = qm
                                        enddo
                                    endif
                                endif
                            else
                                !   ******  if so, ju can be compressed  ********************************
                                irul = Iru(lasti)
                                Iju(k) = irul + 1
                                if ( Ju(irul)/=k ) Iju(k) = Iju(k) - 1
                            endif
                        endif LUKY
                        Iru(k) = Iju(k)
                        Iu(k+1) = Iu(k) + luk
                        !
                        !   ******  update iru, jru  ********************************************
                        i = k
                        exit LOOP
                    else
                        i1 = Jrl(i)
                        qm = np1
                        jmin = Iru(i)
                        jmax = Iju(i) + Iu(i+1) - Iu(i) - 1
                        long = jmax - jmin
                        if ( long>=0 ) then
                            jtmp = Ju(jmin)
                            if ( jtmp/=k ) then
                                !   ******  update irl and jrl, *****************************************
                                long = long + 1
                                cend = Ijl(i) + Il(i+1) - Il(i)
                                Irl(i) = Irl(i) + 1
                                if ( Irl(i)<cend ) then
                                    j = Jl(Irl(i))
                                    Jrl(i) = Jrl(j)
                                    Jrl(j) = i
                                endif
                            endif
                            if ( lastid<long ) then
                                lasti = i
                                lastid = long
                            endif
                            !   ******  and merge the corresponding rows into the kth row  **********
                            do j = jmin, jmax
                                vj = Ju(j)
                                do
                                    m = qm
                                    qm = Q(m)
                                    if ( qm>=vj ) then
                                        if ( qm/=vj ) then
                                            luk = luk + 1
                                            Q(m) = vj
                                            Q(vj) = qm
                                            qm = vj
                                        endif
                                        exit
                                    endif
                                enddo
                            enddo
                        endif
                    endif
                enddo
            else
                qm = np1
                jmin = Irl(i)
                jmax = Ijl(i) + Il(i+1) - Il(i) - 1
                long = jmax - jmin
                if ( long>=0 ) then
                    jtmp = Jl(jmin)
                    if ( jtmp/=k ) long = long + 1
                    if ( jtmp==k ) R(i) = -R(i)
                    if ( lastid<long ) then
                        lasti = i
                        lastid = long
                    endif
                    !   ******  and merge the corresponding columns into the kth column  ****
                    do j = jmin, jmax
                        vj = Jl(j)
                        do
                            m = qm
                            qm = Q(m)
                            if ( qm>=vj ) then
                                if ( qm/=vj ) then
                                    luk = luk + 1
                                    Q(m) = vj
                                    Q(vj) = qm
                                    qm = vj
                                endif
                                exit
                            endif
                        enddo
                    enddo
                endif
            endif
        enddo LOOP
        BACK: do
            i1 = Jru(i)
            if ( R(i)<0 ) then
                R(i) = -R(i)
            else
                rend = Iju(i) + Iu(i+1) - Iu(i)
                if ( Iru(i)<rend ) then
                    j = Ju(Iru(i))
                    Jru(i) = Jru(j)
                    Jru(j) = i
                endif
            endif
            i = i1
            if ( i==0 ) then
                !
                !   ******  update ira, jra, irac  **************************************
                i = Irac(k)
                if ( i==0 ) cycle ALL
            else
                Iru(i) = Iru(i) + 1
                cycle BACK
            endif
            exit BACK
        enddo BACK
        INFINITE: do
            i1 = Jra(i)
            Ira(i) = Ira(i) + 1
            if ( Ira(i)<Ia(R(i)+1) ) then
                irai = Ira(i)
                jairai = Ic(Ja(irai))
                if ( jairai<=i ) then
                    Jra(i) = Irac(jairai)
                    Irac(jairai) = i
                endif
            endif
            i = i1
            if ( i==0 ) exit INFINITE
        enddo INFINITE
    enddo ALL
    !
    Ijl(N) = jlptr
    Iju(N) = juptr
    Flag = 0
end subroutine nsfc

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### Name
!!  odrv(3f) [M_odepack] - driver for sparse matrix reordering routines
!!
!!### Description
!!
!!   odrv finds a minimum degree ordering of the rows and columns
!!   of a matrix m stored in (ia,ja,a) format (see below).  for the
!!   reordered matrix, the work and storage required to perform
!!   gaussian elimination is (usually) significantly less.
!!
!!   note.. odrv and its subordinate routines have been modified to
!!   compute orderings for general matrices, not necessarily having any
!!   symmetry.  the miminum degree ordering is computed for the
!!   structure of the symmetric matrix  m + m-transpose.
!!   modifications to the original odrv module have been made in
!!   the coding in subroutine mdi, and in the initial comments in
!!   subroutines odrv and md.
!!
!!   if only the nonzero entries in the upper triangle of m are being
!!   stored, then odrv symmetrically reorders (ia,ja,a), (optionally)
!!   with the diagonal entries placed first in each row.  this is to
!!   ensure that if m(i,j) will be in the upper triangle of m with
!!   respect to the new ordering, then m(i,j) is stored in row i (and
!!   thus m(j,i) is not stored),  whereas if m(i,j) will be in the
!!   strict lower triangle of m, then m(j,i) is stored in row j (and
!!   thus m(i,j) is not stored).
!!
!!
!!### storage of sparse matrices
!!
!!   the nonzero entries of the matrix m are stored row-by-row in the
!!   array a.  to identify the individual nonzero entries in each row,
!!   we need to know in which column each entry lies.  these column
!!   indices are stored in the array ja.  i.e., if  a(k) = m(i,j),  then
!!   ja(k) = j.  to identify the individual rows, we need to know where
!!   each row starts.  these row pointers are stored in the array ia.
!!   i.e., if m(i,j) is the first nonzero entry (stored) in the i-th row
!!   and  a(k) = m(i,j),  then  ia(i) = k.  moreover, ia(n+1) points to
!!   the first location following the last element in the last row.
!!   thus, the number of entries in the i-th row is  ia(i+1) - ia(i),
!!   the nonzero entries in the i-th row are stored consecutively in
!!```text
!!            a(ia(i)),  a(ia(i)+1),  ..., a(ia(i+1)-1),
!!```
!!   and the corresponding column indices are stored consecutively in
!!```text
!!            ja(ia(i)), ja(ia(i)+1), ..., ja(ia(i+1)-1).
!!```
!!   when the coefficient matrix is symmetric, only the nonzero entries
!!   in the upper triangle need be stored.  for example, the matrix
!!```text
!!             ( 1  0  2  3  0 )
!!             ( 0  4  0  0  0 )
!!         m = ( 2  0  5  6  0 )
!!             ( 3  0  6  7  8 )
!!             ( 0  0  0  8  9 )
!!```
!!   could be stored as
!!```text
!!            - 1  2  3  4  5  6  7  8  9 10 11 12 13
!!         ---+--------------------------------------
!!         ia - 1  4  5  8 12 14
!!         ja - 1  3  4  2  1  3  4  1  3  4  5  4  5
!!          a - 1  2  3  4  2  5  6  3  6  7  8  8  9
!!```
!!   or (symmetrically) as
!!```text
!!            - 1  2  3  4  5  6  7  8  9
!!         ---+--------------------------
!!         ia - 1  4  5  7  9 10
!!         ja - 1  3  4  2  3  4  4  5  5
!!          a - 1  2  3  4  5  6  7  8  9          .
!!```
!!
!!### parameters
!!```text
!!    n    - order of the matrix
!!
!!    ia   - integer one-dimensional array containing pointers to delimit
!!           rows in ja and a.  dimension = n+1
!!
!!    ja   - integer one-dimensional array containing the column indices
!!           corresponding to the elements of a.  dimension = number of
!!           nonzero entries in (the upper triangle of) m
!!
!!    a    - real one-dimensional array containing the nonzero entries in
!!           (the upper triangle of) m, stored by rows.  dimension =
!!           number of nonzero entries in (the upper triangle of) m
!!
!!    p    - integer one-dimensional array used to return the permutation
!!           of the rows and columns of m corresponding to the minimum
!!           degree ordering.  dimension = n
!!
!!    ip   - integer one-dimensional array used to return the inverse of
!!           the permutation returned in p.  dimension = n
!!
!!    nsp  - declared dimension of the one-dimensional array isp.  nsp
!!           must be at least  3n+4k,  where k is the number of nonzeroes
!!           in the strict upper triangle of m
!!
!!    isp  - integer one-dimensional array used for working storage.
!!           dimension = nsp
!!
!!    path - integer path specification.  values and their meanings are -
!!             1  find minimum degree ordering only
!!             2  find minimum degree ordering and reorder symmetrically
!!                  stored matrix (used when only the nonzero entries in
!!                  the upper triangle of m are being stored)
!!             3  reorder symmetrically stored matrix as specified by
!!                  input permutation (used when an ordering has already
!!                  been determined and only the nonzero entries in the
!!                  upper triangle of m are being stored)
!!             4  same as 2 but put diagonal entries at start of each row
!!             5  same as 3 but put diagonal entries at start of each row
!!
!!    flag - integer error flag.  values and their meanings are -
!!               0    no errors detected
!!              9n+k  insufficient storage in md
!!             10n+1  insufficient storage in odrv
!!             11n+1  illegal path specification
!!```
!!
!-----------------------------------------------------------------------
recursive subroutine odrv(N,Ia,Ja,A,P,Ip,Nsp,Isp,Path,Flag)

    integer, intent(in) :: N
    integer,        dimension(*), intent(inout) :: Ia
    integer,        dimension(*), intent(inout) :: Ja
    real(wp),  dimension(*), intent(inout) :: A
    integer,        dimension(*), intent(inout) :: P
    integer,        dimension(*), intent(inout) :: Ip
    integer,        intent(in)     :: Nsp
    integer,        dimension(*), intent(inout) :: Isp
    integer,        intent(in)     :: Path
    integer,        intent(inout)  :: Flag

    logical :: dflag
    integer :: head, l, max, next, q, tmp, v

    !----initialize error flag and validate path specification
    Flag = 0

    if ( Path<1 .or. 5<Path ) then

        !  ** error -- illegal path specified
        Flag = 11*N + 1
        return

    else

        !----allocate storage and find minimum degree ordering
        if ( (Path-1)*(Path-2)*(Path-4)==0 ) then
            max = (Nsp-N)/2
            v = 1
            l = v + max
            head = l + max
            next = head + N
            if ( max<N ) then
                Flag = 10*N + 1
                return
            endif

            call md(N,Ia,Ja,max,Isp(v),Isp(l),Isp(head),P,Ip,Isp(v),Flag)

            !  ** error -- error detected in md
            if ( Flag/=0 ) return
        endif

        !----allocate storage and symmetrically reorder matrix
        if ( (Path-2)*(Path-3)*(Path-4)*(Path-5)==0 ) then
            tmp = (Nsp+1) - N
            q = tmp - (Ia(N+1)-1)
            if ( q<1 ) then
                Flag = 10*N + 1
                return
            endif

            dflag = Path==4 .or. Path==5
            call sro(N,Ip,Ia,Ja,A,Isp(tmp),Isp(q),dflag)
        endif

        return
    endif

    !  ** error -- insufficient storage
    Flag = 10*N + 1

end subroutine odrv

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### Name
!!  sro -- symmetric reordering of sparse symmetric matrix
!!
!!### Description
!!
!!    the nonzero entries of the matrix m are assumed to be stored
!!    symmetrically in (ia,ja,a) format (i.e., not both m(i,j) and m(j,i)
!!    are stored if i ne j).
!!
!!    sro does not rearrange the order of the rows, but does move
!!    nonzeroes from one row to another to ensure that if m(i,j) will be
!!    in the upper triangle of m with respect to the new ordering, then
!!    m(i,j) is stored in row i (and thus m(j,i) is not stored),  whereas
!!    if m(i,j) will be in the strict lower triangle of m, then m(j,i) is
!!    stored in row j (and thus m(i,j) is not stored).
!!
!!
!!### additional parameters
!!
!!   q
!!
!!   : integer one-dimensional work array.  dimension = n
!!
!!   r
!!
!!   : integer one-dimensional work array.  dimension = number of
!!   nonzero entries in the upper triangle of m
!!
!!   dflag
!!
!!   : logical variable.  if dflag = .true., then store nonzero
!!   diagonal elements at the beginning of the row
!!
!-----------------------------------------------------------------------
recursive subroutine sro(N,Ip,Ia,Ja,A,Q,R,Dflag)
    integer,intent(in)          :: N
    integer,intent(in)          :: Ip(*)
    integer,intent(inout)       :: Ia(*)
    integer,intent(inout)       :: Ja(*)
    real(wp),intent(inout) :: A(*)
    integer,intent(inout)       :: Q(*)
    integer,intent(inout)       :: R(*)
    logical,intent(in)          :: Dflag
    !
    real(wp) :: ak
    integer       :: i, ilast, j, jak, jdummy, jmax, jmin, k
    !
    !--phase 1 -- find row in which to store each nonzero
    !----initialize count of nonzeroes to be stored in each row
    do i = 1 , N
        Q(i) = 0
    enddo
    !----for each nonzero element a(j)
    do i = 1 , N
        jmin = Ia(i)
        jmax = Ia(i+1) - 1
        if ( jmin<=jmax ) then
            do j = jmin , jmax
                !--------find row (=r(j)) and column (=ja(j)) in which to store a(j) ...
                k = Ja(j)
                if ( Ip(k)<Ip(i) ) Ja(j) = i
                if ( Ip(k)>=Ip(i) ) k = i
                R(j) = k
                !--------... and increment count of nonzeroes (=q(r(j)) in that row
                Q(k) = Q(k) + 1
            enddo
        endif
    enddo
    !
    !--phase 2 -- find new ia and permutation to apply to (ja,a)
    !----determine pointers to delimit rows in permuted (ja,a)
    do i = 1 , N
        Ia(i+1) = Ia(i) + Q(i)
        Q(i) = Ia(i+1)
    enddo
    !
    !----determine where each (ja(j),a(j)) is stored in permuted (ja,a)
    !----for each nonzero element (in reverse order)
    ilast = 0
    jmin = Ia(1)
    jmax = Ia(N+1) - 1
    j = jmax
    do jdummy = jmin , jmax
        i = R(j)
        if ( .not.Dflag .or. Ja(j)/=i .or. i==ilast ) then
            !
            !------put (off-diagonal) nonzero in last unused location in row
            Q(i) = Q(i) - 1
            R(j) = Q(i)
        else
            !
            !------if dflag, then put diagonal nonzero at beginning of row
            R(j) = Ia(i)
            ilast = i
        endif
        !
        j = j - 1
    enddo
    !
    !--phase 3 -- permute (ja,a) to upper triangular form (wrt new ordering)
    do j = jmin , jmax
        do while ( R(j)/=j )
            k = R(j)
            R(j) = R(k)
            R(k) = k
            jak = Ja(k)
            Ja(k) = Ja(j)
            Ja(j) = jak
            ak = A(k)
            A(k) = A(j)
            A(j) = ak
        enddo
    enddo
    !
end subroutine sro

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This subroutine constructs groupings of the column indices of
!! the Jacobian matrix, used in the numerical evaluation of the
!! Jacobian by finite differences.
!!
!!### Input:
!!
!! N
!!
!! : the order of the matrix.
!!
!! IA,JA
!!
!! : sparse structure descriptors of the matrix by rows.
!!
!! MAXG
!!
!! : length of available storage in the IGP array.
!!
!!### Output:
!!
!! NGRP
!!
!! : number of groups.
!!
!! JGP
!!
!! : array of length N containing the column indices by groups.
!!
!! IGP
!!
!! : pointer array of length NGRP + 1 to the locations in JGP
!! of the beginning of each group.
!!
!! IER
!!
!! : error indicator.  IER = 0 if no error occurred, or 1 if
!! MAXG was insufficient.
!!
!! INCL and JDONE are working arrays of length N.
!-----------------------------------------------------------------------
recursive subroutine jgroup(N,Ia,Ja,Maxg,Ngrp,Igp,Jgp,Incl,Jdone,Ier)
    !
    integer , intent(in) :: N
    integer , intent(in) , dimension(*) :: Ia
    integer , intent(in) , dimension(*) :: Ja
    integer , intent(in) :: Maxg
    integer , intent(out) :: Ngrp
    integer , intent(inout) , dimension(*) :: Igp
    integer , intent(out) , dimension(*) :: Jgp
    integer , intent(inout) , dimension(*) :: Incl
    integer , intent(inout) , dimension(*) :: Jdone
    integer , intent(out) :: Ier
    !
    integer :: i , j , k , kmax , kmin , ncol , ng
    !
    Ier = 0
    do j = 1 , N
        Jdone(j) = 0
    enddo
    ncol = 1
    do ng = 1 , Maxg
        Igp(ng) = ncol
        do i = 1 , N
            Incl(i) = 0
        enddo
        TEST: do j = 1 , N
            ! Reject column J if it is already in a group.--------------------------
            if ( Jdone(j)/=1 ) then
                kmin = Ia(j)
                kmax = Ia(j+1) - 1
                do k = kmin , kmax
                    ! Reject column J if it overlaps any column already in this group.------
                    i = Ja(k)
                    if ( Incl(i)==1 ) cycle TEST
                enddo
                ! Accept column J into group NG.----------------------------------------
                Jgp(ncol) = j
                ncol = ncol + 1
                Jdone(j) = 1
                do k = kmin , kmax
                    i = Ja(k)
                    Incl(i) = 1
                enddo
            endif
        enddo TEST
        ! Stop if this group is empty (grouping is complete).-------------------
        if ( ncol==Igp(ng) ) then
            Ngrp = ng - 1
            return
        endif
    enddo
    ! Error return if not all columns were chosen (MAXG too small).---------
    if ( ncol<=N ) then
        Ier = 1
        return
    else
        ng = Maxg
    endif

    Ngrp = ng - 1
end subroutine jgroup

end module odepack_sparse
