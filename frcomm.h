c     frcomm.h
c***********************************************************************
c     BEGIN NFREYA (fr..) common blocks
c***********************************************************************


      include 'frname_decl.h'

c................................................................

c     In each block the integers follow the real*8 variables, so that
c     the real*8 variables are aligned.

      common /numbrs/ zero,one,two,half,pi,nion

c................................................................

      common /nub/
     &   bion(ke,kb),bneut(ke,kb),ebeam(ke,kb)
     &  ,fap(ke,kb),fwall(ke,kb)
     &  ,hibrz(kz,ke,kb),hicmz(kz,ke,kb,3)
     &  ,ftrapfi(kz,ke,kb),angmpz(kz,ke,kb)
     &  ,pbeam(ke,kb)
     &  ,zzi(kz,kion),zne(kz),zni(kz,kion)
     &  ,zte(kz),psivol(kz)
     &  ,zeffctv(kz)
     &  ,ibion(kb),mfm1

c................................................................

      common /nub2/
     &   forb(ke,kb),fb11(ke,kb),fb10(ke,kb)
     &  ,fb01(ke,kb),fb00(ke,kb),fber(ke,kb)
     &  ,hdepz(kz,ke,kb)
     &  ,pinsid(kf),potsid(kf),rinsid(kf),rotsid(kf)
     &  ,wb11(ke,kb),wb10(ke,kb)
     &  ,wb01(ke,kb),wb00(ke,kb)
     &  ,zetaz(kz,ke,kb)

      pointer xpts,ypts,zpts,rpts  ! (1:npart)
      pointer vx,vy,vz  ! (1:npart)
      dimension xpts(:),ypts(:),zpts(:),rpts(:),vx(:),vy(:),vz(:)   
      common /xyzpts/ xpts,ypts,zpts,rpts,vx,vy,vz

c................................................................

      common /nub3/
     &  znipm(kprim),atwpm(kprim),iz(kimp)
     &  ,atwim(kimp),zniim(kimp),zti(kz),ncont
c     nub3 is used for variables related to the ADAS and Boley stopping
c     cross sections. nouthx and ncorin are in blocks io_ and io.

c................................................................

      common /io/ nout,ncorin

c................................................................

      character*8 namep,namei 

      common /ions/ namep(kprim),namei(kimp),atw(kion),z(k_,kion)

c................................................................
c     ONETWO DIVERGENCE

      common/mhd1/ p(ki,kj),xxx(ki),yyy(kj)
      common/beams/ kblspec(kb),nbeams1(kb)
c................................................................




