# Binary files of RF diffusion coefficients, for `rdcfile`

CQL3D reads the quasilinear diffusion coefficients of TORIC and AORSA from the files `rdcfile(1:nrdc)` (`rdcmod="format1"` or `"aorsa"`). Since 2026-12-28 each file can be text, as before, or binary in the format below. `rdc_multi` recognizes a binary file by its first 8 characters, so **no namelist changes are needed**.

**Why:** for ITER (2 files, 400 x 801 x 60, 10 threads) reading takes 0.26 s instead of 0.60 s. The files have 1.23 GB instead of 2.79 GB, and all digits instead of 11.

## Format

Fortran `access="stream"`, `form="unformatted"`: no record markers, little endian (as on x86).

| Item | Type | Text file has |
|---|---|---|
| `CQLRDC01` | 8 characters | |
| `n_uprp`, `n_upar`, `n_psi`, 0 | 4 x integer*4 | the same, without the 0 |
| `vc_cgs`, `upar_min`, `upar_max` | 3 x real*8 | the same |
| `rho_a(n_psi)`, `uprp(n_uprp)`, `upar(n_upar)` | real*8 | the same |
| `cqlb`, `cqlc`, `cqle`, `cqlf`, one after the other, each `(n_uprp,n_upar,n_psi)` in Fortran order: `uprp` runs fastest, then `upar`, then the radius | real*8 | the same |

- Order, units (cgs) and signs are those of the text file.
- All reals must be real*8, also where the code uses another kind.
- Nothing follows after `cqlf`.
- Size in bytes: `48 + 8*(n_psi+n_uprp+n_upar) + 32*n_uprp*n_upar*n_psi`. CQL3D stops with a message if this does not agree.

## To do in TORIC

`tt_qld_writecql` in `src/tt_mod_qld.F` (seen at commit 972d0ba). It writes every number at a known position already, so little changes. Suggested: a switch in the namelist `/qldinp/` beside `ascii_out`.

1. **Header (rank 0):** open with `access='stream',form='unformatted',status='replace'`. Write `'CQLRDC01'`, then `nuprp_qld,nupar_qld,npsi_qld,0`, then `vc_cgs,-1._r8,1._r8`, then `phi_qld(1:npsi_qld)`, `u_prpmesh(1:nuprp_qld)`, `u_parmesh(1:nupar_qld)`.
   In the present text header `-1.0,1.0` have no kind. In a binary file they need `_r8`.
2. **Coefficients:** no `tt_totext_e18`. The place of `rdc_cql(:,:,ic)` of one surface, counted from 0, is `ihead + 8*((ic-1)*ntot + ifirst)`, with integer*8 numbers.
   - Parallel: `MPI_FILE_WRITE_AT(ifile,ipos,rdc_cql(1,1,ic),nvel,MPI_DOUBLE_PRECISION,mpistat,ierr)`
   - Serial: `write(lun87,pos=1+ipos) rdc_cql(:,:,ic)`
3. An old, longer file with the same name must be replaced, not overwritten in place. `status='replace'` does this.
4. `tests/run_tests.py` reads the text files (`read_du0u0`) and needs the same change. The Python lines below can be used.

## To do in AORSA

`src/aorsa2dMain.F` (seen at commit 1884e7c), where it writes `out_cql3d.coefe` (unit 40) and `out_cql3d.coef1` to `coef4` (units 41-44): the `open` statements near line 1335, the `write` statements from line 9365 on.

1. Open the files with `access='stream',form='unformatted',status='replace'`.
2. Replace the block of `write` statements of each species by a call of the routine below, for example
   `call write_rdc(41, nuper, nupar, nnoderho, vc1_cgs_cql3d, UminPara, UmaxPara, rhon, uperp, upara, bqlavg_i1, cqlavg_i1, eqlavg_i1, fqlavg_i1)`
3. **Leave out the mass** (`xme`, `xmi1`, ...) that is written last in the text files. CQL3D does not use it.
4. `dql_write_nc`, called right after each file is closed, reads the text file again to make a netCDF file. It needs the same change.

## Writer in Fortran

Fixed form, as in both codes.

```fortran
      subroutine write_rdc(iu, nuprp, nupar, npsi, vc_cgs, upmin,
     & upmax, rho, uprp, upar, b, c, e, f)
      use iso_fortran_env, only: int32, real64
      implicit none
      integer, intent(in) :: iu, nuprp, nupar, npsi
      real(real64), intent(in) :: vc_cgs, upmin, upmax
      real(real64), intent(in) :: rho(npsi), uprp(nuprp), upar(nupar)
      real(real64), dimension(nuprp,nupar,npsi), intent(in) :: b,c,e,f
!     iu: access='stream',form='unformatted',status='replace'
      write(iu) 'CQLRDC01'
      write(iu) int((/nuprp,nupar,npsi,0/),int32)
      write(iu) vc_cgs, upmin, upmax
      write(iu) rho, uprp, upar
      write(iu) b, c, e, f
      end subroutine write_rdc
```

The arrays must have exactly these sizes. If they are allocated larger, pass sections, such as `bqlavg_i1(1:nuper,1:nupar,1:nnoderho)`.

## In Python

```python
import numpy as np

def write_rdc(name, vc_cgs, upmin, upmax, rho, uprp, upar, coefs):
    """coefs: the arrays b, c, e, f, each [i_uprp, i_upar, i_psi]"""
    with open(name, 'wb') as g:
        g.write(b'CQLRDC01')
        np.array([len(uprp), len(upar), len(rho), 0], '<i4').tofile(g)
        for x in ([vc_cgs, upmin, upmax], rho, uprp, upar):
            np.asarray(x, '<f8').tofile(g)
        for x in coefs:
            g.write(np.asarray(x, '<f8').tobytes(order='F'))

def read_rdc(name):
    with open(name, 'rb') as g:
        assert g.read(8) == b'CQLRDC01'
        n = np.fromfile(g, '<i4', 4)
        head = np.fromfile(g, '<f8', 3)
        rho, uprp, upar = (np.fromfile(g, '<f8', k) for k in (n[2], n[0], n[1]))
        coefs = [np.fromfile(g, '<f8', int(n[0])*n[1]*n[2]).reshape(n[:3], order='F') for _ in range(4)]
    return head, rho, uprp, upar, coefs
```

## Check, and existing files

- `python3 python/rdc_text2bin.py TEXTFILE BINARYFILE` converts an existing text file. CQL3D gives bitwise the same results with both.
- To check a new writer, write one case as text and as binary, convert the text file, and compare the two binary files with `read_rdc`. They must agree to about 1 part in 10^10, since the text has 11 digits. For the same reason, results of CQL3D then differ slightly from those with the text file.
- `rdcmod="format2"` (separate files for each radius) reads text only.
