CMPIINSERT_INCLUDE
      include 'mpilib.h'
CMPIINSERT_START
      call MPI_INIT(mpiierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,mpisize,mpiierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD,mpirank,mpiierr)
      if(mpirank.eq.0) PRINT *,'MPISIZE ===',mpisize
      if(mpirank.eq.0) then
         mpitime = MPI_WTIME()
      endif
CMPIINSERT_FINISH
      if(mpirank.eq.0) then
         write(*,*) 'MPI Full time =',MPI_WTIME()-mpitime
      endif
      call MPI_FINALIZE(mpiierr)
CMPIINSERT_MPIWORKER_KRF
         mpiworker= MOD(krf-1,mpisize) !SF[2026-12-27] rank 0 works too
CMPIINSERT_MPIWORKER_IRAYKRF
      iraykrf= iray + nrayn*(krf-1) 
         mpiworker= MOD(iraykrf-1,mpisize) !SF[2026-12-27] rank 0 works too
CMPIINSERT_MPIWORKER_I
         mpiworker= MOD(i-1,mpisize) !SF[2026-12-27] rank 0 works too
CMPIINSERT_BARRIER
      call tmr_on_barr
      call MPI_BARRIER(MPI_COMM_WORLD,mpiierr)
      call tmr_off_barr
CMPIINSERT_BCAST_RDC_GRID
      call tmr_on_bcast
      call MPI_BCAST(n_uprp,1,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(n_upar,1,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(n_psi,1,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(vc_cgs,1,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(upar_min,1,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(upar_max,1,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_BCAST_RDC
      call tmr_on_bcast
      call MPI_BCAST(rho_a,n_psi,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(uprp,n_uprp,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(upar,n_upar,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(rdc_cqlb,n_uprp*n_upar*n_psi,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(rdc_cqlc,n_uprp*n_upar*n_psi,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(rdc_cqle,n_uprp*n_upar*n_psi,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(rdc_cqlf,n_uprp*n_upar*n_psi,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_BCAST_NRAYN
      call tmr_on_bcast
      call MPI_BCAST(nrayn,1,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(nray,nmodsa,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(nharm,nmodsa,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(freqcy,nmodsa,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(omega,nmodsa,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_BCAST_NRAYELTS
      call tmr_on_bcast
      call MPI_BCAST(nrayelts,1,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(nrayelt,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_BCAST_RAYS_DATA
      call tmr_on_bcast
      call MPI_BCAST(nharm1,nmodsa,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(nharms,nmodsa,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(jslofas,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(nurefls,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(keiks,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(jpes,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(jpis,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(istarts,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(iprmt5,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(jhlfs,nrayn*mrfn,
     +     MPI_INTEGER,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(sxxrt,nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(skpsi,nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(skth,nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(skphi,nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(delpwr,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(fluxn,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(seikon,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(spsi,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(sdpwr,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(sbtot,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(sene,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(salphac,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(salphal,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(ws,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(wr,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(wz,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(wnpar,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(wnper,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(wphi,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(wdnpar,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(cwexde,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(cweyde,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(cwezde,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_IF_RANK_NE_0_RETURN
      if(mpirank.ne.0) return 
CMPIINSERT_IF_RANK_EQ_0
      if(mpirank.eq.0) then 
CMPIINSERT_IF_RANK_EQ_MPIWORKER
      if(mpirank.eq.mpiworker) then
CMPIINSERT_ENDIF_RANK
      endif  ! for if(mpirank.eq.***)
CMPIINSERT_SEND_URFPWR
      call tmr_on_send
      if(mpirank.ne.0) then !rank 0 has the data in place
         ! Count number of elements for this ray
         irayis=0 
         do is=1,nrayelt(iray,krf)! Loop over ray elements
            if(ipwr(is).eq.1) irayis=irayis+1 ! incremented up to nrayis
         enddo
         nrayis=irayis
         mpisz=nrayis ! number of elements 
         irayis=0 
         do is=1,nrayelt(iray,krf)! Loop over ray elements
           if(ipwr(is).eq.1)  then
             irayis=irayis+1 ! incremented up to nrayis
             urftmp(0*mpisz+irayis)= urfpwr(is,iray,krf)
             urftmp(1*mpisz+irayis)= urfpwrc(is,iray,krf)
             urftmp(2*mpisz+irayis)= urfpwrl(is,iray,krf)
             urftmp(3*mpisz+irayis)= scalurf(is,iray,krf)
             urftmp(4*mpisz+irayis)= salphac(is,iray,krf)
           endif
         enddo
         mpitag= iray + nrayn*(krf-1) ! combined: ray-number + wave-mode
         call MPI_SEND(ipwr, nrayelts,
     +        MPI_INTEGER1,
     +        0, mpitag, 
     +        MPI_COMM_WORLD,mpiierr)
         call MPI_SEND(urftmp, 5*mpisz,
     +        MPI_DOUBLE_PRECISION,
     +        0, mpitag, 
     +        MPI_COMM_WORLD,mpiierr)
      endif !-----------------------------------------------------------
      call tmr_off_send
      
CMPIINSERT_RECV_URFPWR
      call tmr_on_recv
      if(mpirank.eq.0 .and. mpiworker.ne.0) then !-------------------------------------------
         call MPI_RECV(ipwr, nrayelts,
     +        MPI_INTEGER1,
     +        MPI_ANY_SOURCE, MPI_ANY_TAG, 
     +        MPI_COMM_WORLD,mpistatus,mpiierr)
         mpitag=mpistatus(MPI_TAG) 
         call MPI_RECV(urftmp, nrayelts*5,
     +        MPI_DOUBLE_PRECISION,
     +        MPI_ANY_SOURCE, mpitag, 
     +        MPI_COMM_WORLD,mpistatus,mpiierr)
         mpiray=MOD(mpitag-1,nrayn)+1  ! determine which ray
         mpikrf=(mpitag-mpiray)/nrayn +1 ! determine which krf wave mode
         ! Get mpisz5 (Number of elements received)
         call MPI_GET_COUNT(mpistatus, 
     +        MPI_DOUBLE_PRECISION,mpisz5,mpiierr) 
         mpisz= mpisz5/5 ! urftmp contains 5 arrays
         irayis=0 
         do is=1,nrayelt(mpiray,mpikrf)! Loop over ray elements
           if(ipwr(is).eq.1)  then
             irayis=irayis+1 ! incremented up to nrayis==mpisz
             urfpwr(is,mpiray,mpikrf)=  urftmp(0*mpisz+irayis)
             urfpwrc(is,mpiray,mpikrf)= urftmp(1*mpisz+irayis) 
             urfpwrl(is,mpiray,mpikrf)= urftmp(2*mpisz+irayis) 
             scalurf(is,mpiray,mpikrf)= urftmp(3*mpisz+irayis) 
             salphac(is,mpiray,mpikrf)= urftmp(4*mpisz+irayis)
           endif
         enddo
      endif !-----------------------------------------------------------
      call tmr_off_recv
      
CMPIINSERT_BCAST_URFPWR
      call tmr_on_bcast
      call MPI_BCAST(urfpwr,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(urfpwrc,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(urfpwrl,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(scalurf,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(salphac,nrayelts*nrayn*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
     
CMPIINSERT_SEND_URFB0
      call tmr_on_send
      if(mpirank.eq.mpiworker .and. mpirank.ne.0) then !----------------
        mpisz=iyjx*lrz ! number of elements in urfb(i,j,lr)
        call dcopy(mpisz,urfb(1,1,1,krf),1,  urfbwk(0*mpisz+1),1) !         1 : mpisz
        call dcopy(mpisz,urfc(1,1,1,krf),1,  urfbwk(1*mpisz+1),1) ! 1*mpisz+1 : 2*mpisz
        mpisz3=2*mpisz ! the last elem. in above
        urfbwk(mpisz3+0*lrz+1 : mpisz3+1*lrz) = powrfl(1:lrz,krf) !linear damp.
        urfbwk(mpisz3+1*lrz+1 : mpisz3+2*lrz) = powrfc(1:lrz,krf) !coll.damp.
        mpitag= krf ! wave-mode
        call MPI_SEND(urfbwk, mpisz3+2*lrz,
     +       MPI_DOUBLE_PRECISION,
     +       0, mpitag, 
     +       MPI_COMM_WORLD,mpiierr)
      endif !-----------------------------------------------------------
      call tmr_off_send
CMPIINSERT_RECV_URFB0
      call tmr_on_recv
      if(mpirank.eq.0 .and. mpiworker.ne.0) then !-------------------------------------------
        mpisz=iyjx*lrz ! number of elements in urfb(i,j,lr)
        mpisz3=2*mpisz ! storage size for urfb,urfc
        call MPI_RECV(urfbwk, mpisz3+2*lrz,
     +       MPI_DOUBLE_PRECISION,
     +       MPI_ANY_SOURCE, MPI_ANY_TAG, 
     +       MPI_COMM_WORLD,mpistatus,mpiierr)
        mpitag=mpistatus(MPI_TAG) 
        mpikrf=mpitag ! determine which krf wave mode
        ij=0 
        do ll=1,lrz
        call tdnflxs(lmdpln(ll))
        do j=1,jx
        do i=1,iy
           ij=ij+1 
           urfb(i,j,indxlr_,mpikrf)=urfb(i,j,indxlr_,mpikrf)
     +                             +urfbwk(0*mpisz+ij)
           urfc(i,j,indxlr_,mpikrf)=urfc(i,j,indxlr_,mpikrf)
     +                             +urfbwk(1*mpisz+ij)
        enddo
        enddo
        enddo ! ll
      endif !-----------------------------------------------------------
      call tmr_off_recv

CMPIINSERT_BCAST_URFB0
      call tmr_on_bcast
      call MPI_BCAST(urfb,iyjx*lrz*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(urfc,iyjx*lrz*mrfn,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast


CMPIINSERT_SEND_EFLUXWK
      call tmr_on_send
      if(mpirank.eq.mpiworker .and. mpirank.ne.0) then !----------------
        call dcopy(mpisz,efluxwk(1,i),1,tem2(1),1)
        mpitag= i ! i=1,lrzmax
        call MPI_SEND(tem2, mpisz,
     +       MPI_DOUBLE_PRECISION,
     +       0, mpitag, 
     +       MPI_COMM_WORLD,mpiierr)
      endif !-----------------------------------------------------------
      call tmr_off_send
CMPIINSERT_RECV_EFLUXWK
      call tmr_on_recv
      if(mpirank.eq.0 .and. mpiworker.ne.0) then !-------------------------------------------
        call MPI_RECV(tem2, mpisz,
     +       MPI_DOUBLE_PRECISION,
     +       MPI_ANY_SOURCE, MPI_ANY_TAG, 
     +       MPI_COMM_WORLD,mpistatus,mpiierr)
        mpitag=mpistatus(MPI_TAG) 
        mpil_=mpitag ! determine which radial surface sent the data
        call dcopy(mpisz,tem2(1),1,efluxwk(1,mpil_),1)
      endif !-----------------------------------------------------------
      call tmr_off_recv
      
CMPIINSERT_SEND_FUS
      call tmr_on_send
      if(mpirank.eq.mpiworker .and. mpirank.ne.0) then !----------------
        mpisz=4
        call dcopy(mpisz, fuspwrv(1,lr_), 1,buff(0*mpisz+1),1)
        call dcopy(mpisz, fuspwrm(1,lr_), 1,buff(1*mpisz+1),1)
        call dcopy(mpisz, sigf(1,lr_),    1,buff(2*mpisz+1),1)
        call dcopy(mpisz, sigm(1,lr_),    1,buff(3*mpisz+1),1)
        mpitag= lr_ ! over flux surfaces =1,lrz
        call MPI_SEND(buff, mpisz*4,
     +       MPI_DOUBLE_PRECISION,
     +       0, mpitag, 
     +       MPI_COMM_WORLD,mpiierr)
      endif !-----------------------------------------------------------
      call tmr_off_send
CMPIINSERT_RECV_FUS
      call tmr_on_recv
      if(mpirank.eq.0 .and. mpiworker.ne.0) then !-------------------------------------------
        mpisz=4
        call MPI_RECV(buff, mpisz*4,
     +       MPI_DOUBLE_PRECISION,
     +       MPI_ANY_SOURCE, MPI_ANY_TAG, 
     +       MPI_COMM_WORLD,mpistatus,mpiierr)
        mpitag=mpistatus(MPI_TAG) 
        mpil_=mpitag ! determine which radial surface sent the data
        call dcopy(mpisz, buff(0*mpisz+1),1, fuspwrv(1,mpil_),1)
        call dcopy(mpisz, buff(1*mpisz+1),1, fuspwrm(1,mpil_),1)
        call dcopy(mpisz, buff(2*mpisz+1),1, sigf(1,mpil_),   1)
        call dcopy(mpisz, buff(3*mpisz+1),1, sigm(1,mpil_),   1)
      endif !-----------------------------------------------------------
      call tmr_off_recv

CMPIINSERT_BCAST_EFLUX
      call tmr_on_bcast
      call MPI_BCAST(eflux(1,nn),nena,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast

CMPIINSERT_BCAST_EFLUX_NPA
      call tmr_on_bcast
      call MPI_BCAST(eflux_npa(1,nn),nen_npa,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast

CMPIINSERT_BCAST_FUS
      call tmr_on_bcast
      call MPI_BCAST(fuspwrv(1,1),4*lrors,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(fuspwrm(1,1),4*lrors,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(sigf(1,1),4*lrors,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call MPI_BCAST(sigm(1,1),4*lrors,
     +     MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
     
CMPIINSERT_TIMER_RANK
      nranks=mpisize
      myrank=mpirank
CMPIINSERT_TIMER_GATHER
      call MPI_GATHER(buf,5*ntimers,MPI_DOUBLE_PRECISION,
     +     bufall,5*ntimers,MPI_DOUBLE_PRECISION,0,
     +     MPI_COMM_WORLD,mpiierr)
CMPIINSERT_OWN_GATHER
      integer mcnt(0:mpisize-1),mdsp(0:mpisize-1)
      if (mpisize.eq.1) return
      mcnt=0
      do ll=1,lrors
        mcnt(iowner(ll))=mcnt(iowner(ll))+n1
      enddo
      mdsp(0)=0
      do i=1,mpisize-1
        mdsp(i)=mdsp(i-1)+mcnt(i-1)
      enddo
      call tmr_on_bcast
      call MPI_ALLGATHERV(MPI_IN_PLACE,0,MPI_DOUBLE_PRECISION,
     +     a,mcnt,mdsp,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_OWN_BCAST
      call tmr_on_bcast
      call MPI_BCAST(a,n1,
     +     MPI_DOUBLE_PRECISION,iowner(ll),MPI_COMM_WORLD,mpiierr)
      call tmr_off_bcast
CMPIINSERT_OWN_SWAP
      if (mpirank.eq.0) then
        q=>p
        allocate(b(size(p,1),size(p,2),size(p,3),1))
        call tmr_on_recv
        call MPI_RECV(b,nb,MPI_DOUBLE_PRECISION,iowner(l_),l_,
     +       MPI_COMM_WORLD,mpistatus,mpiierr)
        call tmr_off_recv
        p(m1:,m2:,1:,l_:)=>b
      else
        call tmr_on_send
        call MPI_SEND(p(m1,m2,1,l_),nb,MPI_DOUBLE_PRECISION,0,l_,
     +       MPI_COMM_WORLD,mpiierr)
        call tmr_off_send
      endif
