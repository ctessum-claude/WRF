#!/usr/bin/env python3
"""Extra New Tiedtke stage tapes for the complete scheme (2026-12-13).

Applied to the output of ntiedtke_esm_patch.py (which it runs first), so every
existing tape is unchanged and these are added beside them.  Nothing in the
physics changes.  Prefixes, each at the routine's OWN exit (CLAUDE.md, N113):

  bm_  cumastrn 3.0, the base mass flux just before cuascn
  as_  cuascn's exit, read in cumastrn right after the call (its outputs), plus
       cuascn's own locals (kup, zbuo, zlrain, pdmfen) taped inside it
  dl_  cudlfsn's exit (between the two downdraught calls)
  dd_  cuddrafn's exit
  cl_  the closure and both mass-flux rescalings: cumastrn's state immediately
       before the cuflxn call
  fx2_ extra cumastrn locals at the existing fx_ boundary (before cudtdqn)
  tq_  cudtdqn's exit
  uv_  the momentum sweeps and their limiter, just before cududvn, and cududvn's
       exit
  ke_  the kinetic-energy dissipation heating
  ntiedtke_esm_patch_s5.py <cu_ntiedtke.F90> <out.F90>
"""
import subprocess
import sys

src, out = sys.argv[1], sys.argv[2]
subprocess.check_call([sys.executable, "ntiedtke_esm_patch.py", src, out])
s = open(out).read()


def sub(old, new, n=1):
    global s
    assert s.count(old) == n, (s.count(old), old[:100])
    s = s.replace(old, new)


def dumps(prefix, names, cond="esm_dump_inner"):
    lines = [f"      if ({cond}) then"]
    for n in names:
        if isinstance(n, tuple):
            tag, expr = n
        else:
            tag, expr = n, n
        lines.append(f"        call esm_dump_var('{prefix}{tag}', {expr})")
    lines.append("      endif")
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------ bm_: before cuascn
sub("""!------------------------------------------------------
!*    4.0   determine cloud ascent for entraining plume
!------------------------------------------------------
""", dumps("bm_", ["zmfub", "zdhpbl", "upbl", "ldcum", "ktype", "kcbot",
                   ("ptte", "ptte"), ("pqte", "pqte")]) + """!------------------------------------------------------
!*    4.0   determine cloud ascent for entraining plume
!------------------------------------------------------
""")

# ------------------------------------------------------------ as_: cuascn exit
sub("""     &     kdpl,     pmfude_rate)

!*     (b) check cloud depth and change entrainment rate accordingly""",
    """     &     kdpl,     pmfude_rate)
""" + dumps("as_", ["ptu", "pqu", "plu", ("pmfu", "pmfu"), ("pmfus", "zmfus"), ("pmfuq", "zmfuq"),
                    ("pmful", "zmful"), ("plude", "plude"), ("pdmfup", "zdmfup"), ("plglac", "zlglac"),
                    "kcbot", "kctop", "ictop0", "ktype", "ldcum", "wup", "pmfude_rate",
                    ("ptenh", "ztenh"), ("pqenh", "zqenh"), ("klab", "ilab"), ("pmfub", "zmfub"),
                    ("puu", "zuu"), ("pvu", "zvu")]) + """
!*     (b) check cloud depth and change entrainment rate accordingly""")

# cuascn's own locals, at its exit (before the final kcbot/wup block, and after)
sub("""!----------------------------------------------------------------------
! 5.       final calculations
! ------------------
      do jl = 1,klon
       if ( kctop(jl) == -1 ) ldcum(jl) = .false.""",
    dumps("as_", ["kup", "zbuo", "zlrain", "pdmfen", ("wup_raw", "wup"), ("zdpmean", "zdpmean"),
                  ("kctop_raw", "kctop")]) + """!----------------------------------------------------------------------
! 5.       final calculations
! ------------------
      do jl = 1,klon
       if ( kctop(jl) == -1 ) ldcum(jl) = .false.""")

# ------------------------------------------- dl_: cudlfsn exit; dd_: cuddrafn exit
sub("""     &     idtop,    loddraf)
!*     (b)  determine downdraft t,q and fluxes in 'cuddrafn'""",
    """     &     idtop,    loddraf)
""" + dumps("dl_", ["ztd", "zqd", "zud", "zvd", "pmfd", "zmfds", "zmfdq", "zdmfdp", "idtop", "loddraf",
                    "zrfl", "ktype", "ictop0"]) + """!*     (b)  determine downdraft t,q and fluxes in 'cuddrafn'""")
sub("""     &     pmfd,     zmfds,    zmfdq,    zdmfdp,   pmfdde_rate)
!-----------------------------------------------------------
      end if""",
    """     &     pmfd,     zmfds,    zmfdq,    zdmfdp,   pmfdde_rate)
""" + dumps("dd_", ["ztd", "zqd", "zud", "zvd", "pmfd", "zmfds", "zmfdq", "zdmfdp", "pmfdde_rate"]) + """!-----------------------------------------------------------
      end if""")

# ---------------------------------------------- cl_: just before the cuflxn call
sub("""!----------------------------------------------------------
!*    7.0      determine final convective fluxes in 'cuflx'
!----------------------------------------------------------
""", dumps("cl_", ["pmfu", "pmfd", "zmfus", "zmfds", "zmfuq", "zmfdq", "zmful", "plude", "zdmfup",
                   "zdmfdp", "pmfude_rate", "pmfdde_rate", "ktype", "ldcum", "kcbot", "kctop", "idtop",
                   "loddraf", "zmfub", "zmfub1", "ztauc", "ztaubl", "zcape", "zcape1", "zcape2", "zheat",
                   "upbl", "zmfs", "kdpl"]) + """!----------------------------------------------------------
!*    7.0      determine final convective fluxes in 'cuflx'
!----------------------------------------------------------
""")

# ------------------------------------------- fx2_: extra locals at the fx_ boundary
sub("""!*    8.0      update tendencies for t and q in subroutine cudtdq""",
    dumps("fx2_", ["pmfude_rate", "pmfdde_rate", "idtop", "loddraf", "ktype", "ldcum", "ztenh", "zqenh",
                   "zgeoh", "pgeo", "prsfc", "pssfc", "zmfuub"]) +
    """!*    8.0      update tendencies for t and q in subroutine cudtdq""")

# ------------------------------------------------------------- tq_: cudtdqn exit
sub("""                 zdmfup,zdmfdp,zdpmel,ptte,pqte,pcte)
""", """                 zdmfup,zdmfdp,zdpmel,ptte,pqte,pcte)
""" + dumps("tq_", ["ptte", "pqte", "pcte"]))

# ------------------------------------------------ uv_: before and after cududvn
sub("""      call cududvn(klon,klev,itopm2,ktype,kcbot,kctop, &
                  ldcum,ztmst,paph,puen,pven,zmfuus,zmfdus,zuu,  &
                  zud,zvu,zvd,pvom,pvol)
""", dumps("uv_", ["zuu", "zvu", "zud", "zvd", "zmfuus", "zmfdus", "zmfs", "pvom", "pvol"]) +
    """      call cududvn(klon,klev,itopm2,ktype,kcbot,kctop, &
                  ldcum,ztmst,paph,puen,pven,zmfuus,zmfdus,zuu,  &
                  zud,zvu,zvd,pvom,pvol)
""" + dumps("uv_", [("pvom_out", "pvom"), ("pvol_out", "pvol"), ("ptte_in", "ptte")]))

open(out, "w").write(s)
print(f"wrote {out} (s5 tapes)")
