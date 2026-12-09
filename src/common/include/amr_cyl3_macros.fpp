#! 3D cylindrical AMR: coarse-to-fine interpolation of the (r, theta) momentum pair of one fine cell.
#!
#! The (r, theta) basis turns with theta, so the two components of a uniform momentum differ from cell to cell and between a parent
#! and its children. The pair is interpolated as a vector: every stencil cell's pair is first turned into the basis of the parent
#! cell (a cell kz cells away in theta is at the angle kz*dth from it), the two components are interpolated like any other variable,
#! and the result is turned into the child's basis, which is at the angle xiz*dth from the parent's. Restriction turns the children
#! back (s_amr_restrict_*), so the children still average to the parent.
#!
#! Expands inside an interpolation kernel and uses its stencil variables (ci, cj, ck, xix, xiy, xiz, u0, xm, xp, ym, yp, zm, zp, d2,
#! d3 and, for the quartic, ky, kz, iq, q5, pl, ln, wy, wz, cyl), plus jc, kz, a1, a2, cr(-2:2), sr(-2:2), rv(2), ivr and ivt.
#!   q      the coarse patch (scalar fields)          mode   'quart' or 'lin'
#!   dth    the patch's azimuthal spacing             jrow, jb, rr, lcy   arguments of f_amr_cyl_quartic_child (quartic only)
#!   tgt    the fine cell, as a format string taking the variable index
#:def AMR_CYL3_PROLONG_PAIR(q, mode, dth, tgt, jrow='0', jb='0', rr='1', lcy='1')
    do kz = -2, 2
        cr(kz) = cos(real(kz, wp)*${dth}$); sr(kz) = sin(real(kz, wp)*${dth}$)
    end do
    do jc = 1, 2
        #:if mode == 'quart'
            do kz = -wz, wz
                a1 = cr(kz); a2 = -sr(kz)
                if (jc == 2) then; a1 = sr(kz); a2 = cr(kz); end if
                do ky = -wy, wy
                    do iq = -2, 2
                        q5(iq) = a1*real(${q}$(ivr)%sf(ci + iq, cj + ky, ck + kz), wp) + a2*real(${q}$(ivt)%sf(ci + iq, cj + ky, &
                           & ck + kz), wp)
                    end do
                    pl(ky) = f_amr_quartic_child(q5, xix)
                end do
                ln(kz) = pl(0)
                if (d2 .and. .not. cyl) ln(kz) = f_amr_quartic_child(pl, xiy)
                if (d2 .and. cyl) ln(kz) = f_amr_cyl_quartic_child(pl, ${jrow}$, ${jb}$, ${rr}$, ${lcy}$)
            end do
            rv(jc) = ln(0)
            if (d3) rv(jc) = f_amr_quartic_child(ln, xiz)
        #:else
            a1 = 1._wp; a2 = 0._wp
            if (jc == 2) then; a1 = 0._wp; a2 = 1._wp; end if
            u0 = a1*real(${q}$(ivr)%sf(ci, cj, ck), wp) + a2*real(${q}$(ivt)%sf(ci, cj, ck), wp)
            xm = a1*real(${q}$(ivr)%sf(ci - 1, cj, ck), wp) + a2*real(${q}$(ivt)%sf(ci - 1, cj, ck), wp)
            xp = a1*real(${q}$(ivr)%sf(ci + 1, cj, ck), wp) + a2*real(${q}$(ivt)%sf(ci + 1, cj, ck), wp)
            ym = u0; yp = u0
            if (d2) then
                ym = a1*real(${q}$(ivr)%sf(ci, cj - 1, ck), wp) + a2*real(${q}$(ivt)%sf(ci, cj - 1, ck), wp)
                yp = a1*real(${q}$(ivr)%sf(ci, cj + 1, ck), wp) + a2*real(${q}$(ivt)%sf(ci, cj + 1, ck), wp)
            end if
            zm = u0; zp = u0
            if (d3) then
                a1 = cr(-1); a2 = -sr(-1)
                if (jc == 2) then; a1 = sr(-1); a2 = cr(-1); end if
                zm = a1*real(${q}$(ivr)%sf(ci, cj, ck - 1), wp) + a2*real(${q}$(ivt)%sf(ci, cj, ck - 1), wp)
                a1 = cr(1); a2 = -sr(1)
                if (jc == 2) then; a1 = sr(1); a2 = cr(1); end if
                zp = a1*real(${q}$(ivr)%sf(ci, cj, ck + 1), wp) + a2*real(${q}$(ivt)%sf(ci, cj, ck + 1), wp)
            end if
            rv(jc) = f_amr_lin(u0, xm, xp, ym, yp, zm, zp, xix, xiy, xiz)
        #:endif
    end do
    a1 = cos(xiz*${dth}$); a2 = sin(xiz*${dth}$)
    ${tgt.format('ivr')}$ = rv(1)*a1 + rv(2)*a2
    ${tgt.format('ivt')}$ = -rv(1)*a2 + rv(2)*a1
#:enddef
