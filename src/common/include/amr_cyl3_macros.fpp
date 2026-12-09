#! 3D cylindrical AMR: coarse-to-fine interpolation of the (r, theta) momentum pair of one fine cell.
#!
#! The (r, theta) basis turns with theta, so the two components of a uniform momentum differ from cell to cell and between a parent
#! and its children. The pair is interpolated as a vector: every stencil cell's pair is first turned into the basis of the parent
#! cell (a cell kz cells away in theta is at the angle kz*dth from it), the two components are interpolated like any other variable,
#! and the result is turned into the child's basis, which is at the angle xiz*dth from the parent's. Restriction turns the children
#! back (s_amr_restrict_*), so the children still average to the parent.
#!
#! Expands inside an interpolation kernel and uses its stencil variables (ci, cj, ck, xix, xiy, xiz, u0, xm, xp, ym, yp, zm, zp, d2,
#! d3 and, for the quartic, ky, kz, iq, q5, pl, ln, wy, wz, cyl), plus the scalars jc, kz, a1, a2, cd, sd, rv1, rv2, ivr and ivt
#! (no work arrays: NVHPC's OpenMP offload does not compile the guard kernel with them).
#!   q      the coarse patch (scalar fields)          mode   'quart' or 'lin'
#!   dth    the patch's azimuthal spacing             jrow, jb, rr, lcy   arguments of f_amr_cyl_quartic_child (quartic only)
#!   tgt    the fine cell, as a format string taking the variable index
#:def AMR_CYL3_PROLONG_PAIR(q, mode, dth, tgt, jrow='0', jb='0', rr='1', lcy='1')
    #:if mode == 'quart'
        do jc = 1, 2
            do kz = -wz, wz
                cd = cos(real(kz, wp)*${dth}$); sd = sin(real(kz, wp)*${dth}$)
                a1 = cd; a2 = -sd
                if (jc == 2) then
                    a1 = sd; a2 = cd
                end if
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
            u0 = ln(0)
            if (d3) u0 = f_amr_quartic_child(ln, xiz)
            if (jc == 1) rv1 = u0
            if (jc == 2) rv2 = u0
        end do
    #:else
        cd = cos(${dth}$); sd = sin(${dth}$)
        #:for J, V in [(1, 'ivr'), (2, 'ivt')]
            u0 = real(${q}$(${V}$)%sf(ci, cj, ck), wp)
            xm = real(${q}$(${V}$)%sf(ci - 1, cj, ck), wp); xp = real(${q}$(${V}$)%sf(ci + 1, cj, ck), wp)
            ym = u0; yp = u0
            if (d2) then
                ym = real(${q}$(${V}$)%sf(ci, cj - 1, ck), wp); yp = real(${q}$(${V}$)%sf(ci, cj + 1, ck), wp)
            end if
            zm = u0; zp = u0
            if (d3) then
                #:if J == 1
                    zm = cd*real(${q}$(ivr)%sf(ci, cj, ck - 1), wp) + sd*real(${q}$(ivt)%sf(ci, cj, ck - 1), wp)
                    zp = cd*real(${q}$(ivr)%sf(ci, cj, ck + 1), wp) - sd*real(${q}$(ivt)%sf(ci, cj, ck + 1), wp)
                #:else
                    zm = -sd*real(${q}$(ivr)%sf(ci, cj, ck - 1), wp) + cd*real(${q}$(ivt)%sf(ci, cj, ck - 1), wp)
                    zp = sd*real(${q}$(ivr)%sf(ci, cj, ck + 1), wp) + cd*real(${q}$(ivt)%sf(ci, cj, ck + 1), wp)
                #:endif
            end if
            rv${J}$ = f_amr_lin(u0, xm, xp, ym, yp, zm, zp, xix, xiy, xiz)
        #:endfor
    #:endif
    a1 = cos(xiz*${dth}$); a2 = sin(xiz*${dth}$)
    ${tgt.format('ivr')}$ = rv1*a1 + rv2*a2
    ${tgt.format('ivt')}$ = -rv1*a2 + rv2*a1
#:enddef
