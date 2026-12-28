!
!
subroutine tdtrchkd(f1,vp,densty)
  implicit integer (i-n), real*8 (a-h,o-z)

!.............................................................
!     This routine computes the density of species f1, given
!     that vpint=vp(lrindx). This will work for arrays defined on
!     radial as well as the velocity mesh.
!.............................................................
  include 'param.h'
  include 'comm.h'

  dimension f1(0:iyp1,0:jxp1,ngen,0:*),vp(iy,lrza)
  dimension densty(ngen,lrza)
  if (iactst == "disabled") return

  do k=1,ngen
    do l=1,lrors
      call bcast(tam1,zero,jx)
      do i=1,iy_(l)
        do j=1,jx
          tam1(j)=tam1(j)+f1(i,j,k,l)*vp(i,lrindx(l))
        end do
      end do
      densty(k,l)=0.
      do j=1,jx
        densty(k,l)=densty(k,l)+tam1(j)*cint2(j)
      end do
    end do
  end do
  return
end
