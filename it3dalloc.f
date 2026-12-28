c
c
      subroutine it3dalloc
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
CMPIINSERT_INCLUDE

      dimension istat(18)
cdir$ nobounds

c.................................................................
c     Setup CSR storage for iterative, sparse matrix solve,
c     coefficient matrix and rhs/solution matrix.
c     Storage is allocated depending on the settings of soln_method.
c     Storage is provided for coefficient matrix for up to the complete
c     set of equations:
c     soln_method='it3dv'  ==> number of eqns = sum l_=1:lrz {inew*jx}, 
c         where inew=iyh_(l_) + itl_(l_) - 1
c         The number of columns = sum l_=1:lrz {inew*jx*9}
c         (Usually there are 9 coeffs per eqn; the few 12 coeff cases
c          are more than offset the few 2 and 3 coeff cases.)
c     soln_method='it3drv' ==> 
c     
c     
c.................................................................



c     For soln_method='itsol' or 'itsol1', allocate sufficient
c     storage for flux-surface soln with largest number or eqns (l_=1).
c     Specific shape of abd_lapack will be set in impanvc0 for
c     soln_method='itsol1' case.

CMPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'it3dalloc: entering...  soln_method=',
     +           soln_method
CMPIINSERT_ENDIF_RANK

         

      if (   soln_method.eq.'itsol' .or. soln_method.eq.'it3dv'
     +  .or. soln_method.eq.'it3drv') then

CMPIINSERT_IF_RANK_EQ_0
         WRITE(*,*)'icsrij,icsrip,icsrikry,lfil,iwk_ilu = ',
     +              icsrij,icsrip,icsrikry,lfil,iwk_ilu
CMPIINSERT_ENDIF_RANK

         istat(1:18)=0
         allocate( a_csr(icsrij),stat=istat(1))
         allocate(ja_csr(icsrij),stat=istat(2))
         allocate(ia_csr(icsrip),stat=istat(3))
         allocate(alu(iwk_ilu),stat=istat(4))
         allocate(jlu(iwk_ilu),stat=istat(5))
         allocate(ju(icsrip),stat=istat(6))
         allocate(jw_ilu(icsri2),stat=istat(7))
         allocate(w_ilu(icsrip),stat=istat(8))
         allocate(rhs0(icsrip),stat=istat(9))
         allocate( sol(icsrip),stat=istat(10))
         allocate(vv(icsrikry),stat=istat(11))
         i2=11
         if (soln_method .eq. 'it3drv') then
            write(*,*)'icsrijr,icsrijc = ',icsrijr,icsrijc
            allocate(ipofi(iy,lrz),stat=istat(12))
            allocate( ar_csr(icsrijr),stat=istat(13))
            allocate(jar_csr(icsrijr),stat=istat(14))
            allocate(iar_csr(icsrip),stat=istat(15))
            allocate(iac_csr(icsrip),stat=istat(18))
            allocate( ac_csr(icsrijc),stat=istat(16))
            allocate(jac_csr(icsrijc),stat=istat(17))
            i2=18
         endif
         istat0=0
         do i=1,i2 !!12
            if (istat(i).ne.0) then
               write(*,*)'it3dalloc:  i,istat(i)=',i,istat(i)
               istat0=max(istat0,1)
            endif
         enddo
         if (istat0.ne.0) stop 'Allocation problem in it3dalloc'
         
      elseif ( soln_method.eq.'itsol1' ) then
      
CMPIINSERT_IF_RANK_EQ_0
         WRITE(*,*)'lapacki,lapackj,icsrij,icsrip,iwk_ilu = ',
     +              lapacki,lapackj,icsrij,icsrip,iwk_ilu
CMPIINSERT_ENDIF_RANK

         allocate(abd_lapack(lapacki,lapackj),stat=istat(1))
         allocate(a_csr(icsrij),stat=istat(1))
         allocate(ja_csr(icsrij),stat=istat(2))
         allocate(ia_csr(icsrip),stat=istat(3))
         allocate(alu(iwk_ilu),stat=istat(4))
         allocate(jlu(iwk_ilu),stat=istat(5))
         allocate(ju(icsrip),stat=istat(6))
         allocate(jw_ilu(icsri2),stat=istat(7))
         allocate(w_ilu(icsrip),stat=istat(8))
         allocate(rhs0(icsrip),stat=istat(9))
         allocate(sol(icsrip),stat=istat(10))
         allocate(vv(icsrikry),stat=istat(11))
         istat0=0
         do i=1,11
            if (istat(i).ne.0) then
               write(*,*)'it3dalloc:  i,istat(i)=',i,istat(i)
               istat0=max(istat0,1)
            endif
         enddo
         if (istat0.ne.0) stop 'Allocation problem in it3dalloc'
         
      endif
      
CMPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'it3dalloc: exiting...'
CMPIINSERT_ENDIF_RANK

      return
      end
      
c=======================================================================      
      
      subroutine it3ddalloc 
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
CMPIINSERT_INCLUDE

CMPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'it3ddalloc: deallocating...'
CMPIINSERT_ENDIF_RANK

      if ( soln_method.eq.'itsol' .or. soln_method.eq.'it3dv' 
     +     .or. soln_method.eq.'it3drv') then
         if(associated(a_csr)) deallocate(a_csr)
         if(associated(ja_csr)) deallocate(ja_csr)
         if(associated(ia_csr)) deallocate(ia_csr)
         if(associated(alu)) deallocate(alu)
         if(associated(jlu)) deallocate(jlu)
         if(associated(ju)) deallocate(ju)
         if(associated(jw_ilu)) deallocate(jw_ilu)
         if(associated(w_ilu)) deallocate(w_ilu)
         if(associated(rhs0)) deallocate(rhs0)
         if(associated(sol)) deallocate(sol)
         if(associated(vv)) deallocate(vv)
         if (soln_method.eq.'it3drv') then
          if(associated(ar_csr)) deallocate(ar_csr)
          if(associated(jar_csr)) deallocate(jar_csr)
          if(associated(iar_csr)) deallocate(iar_csr)
          if(associated(ac_csr)) deallocate(ac_csr)
          if(associated(jac_csr)) deallocate(jac_csr)
          if(associated(iac_csr)) deallocate(iac_csr)
         endif
         
      elseif ( soln_method.eq.'itsol1' ) then
c        With precond="lu" these are not used
         if (associated(rhs0)) deallocate(abd_lapack,a_csr,ja_csr,
     +        ia_csr,alu,jlu,ju,jw_ilu,w_ilu,rhs0,sol,vv)
         
      elseif ( soln_method.eq.'it3drv' ) then
         
      endif
      
      return
      end
