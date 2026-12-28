!
!
subroutine sigmax(kk)
  implicit integer (i-n), real*8 (a-h,o-z)
!
!mnt  generate a maxwellian with same density and temp as species
!mnt  "kk".

  include 'param.h'
  include 'comm.h'

  if(kk == 0) then
    WRITE(*,*)'sigmax: invalid species number kk=0'
    stop
  endif

  fxllm2=2./3.*energy(kk,lr_)/fions(kk)
  fxppm2=fxllm2
  do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      xll=x(j)*coss(i,l_)
      xpp=x(j)*sinn(i,l_)
      facx=-xll**2/fxllm2
      facy=-xpp**2/fxppm2
      temp3(i,j)=exp(facx+facy)
    end do
  end do
  call bcast(tam1,zero,jx)
  do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      tam1(j)=tam1(j)+temp3(i,j)*cynt2(i,l_)
    end do
  end do
  gn=0.
  do j=1,jx
    gn=gn+tam1(j)*cint2(j)
  end do
  sn=reden(kk,lr_)/gn
30 continue
  do j=0,jx+1
    do i=0,iy_(l_)+1  !YuP[2021-03-11] iy-->iy_(l_)
      temp3(i,j)=temp3(i,j)*sn
    enddo
  enddo

  return
end
