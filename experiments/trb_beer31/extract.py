"""Specialize three recovered TRB routines in a private build directory."""

from pathlib import Path


def statements(source: Path, name: str) -> list[str]:
    """Read the fixed-form subset used by the numeric sections below."""
    lines = []
    for raw in (source / (name + ".f")).read_text(encoding="ascii").splitlines():
        if not raw.strip() or raw[0] in "cC*!":
            continue
        stmt = raw[6:].partition("!")[0].strip()
        if raw[5] not in " 0":
            lines[-1] += " " + stmt
        else:
            lines.append(stmt)
    if lines[0] != f"subroutine {name}" or lines[-1] != "end":
        raise ValueError(f"Unrecognized {name}.f in {source}")
    return lines


def section(lines: list[str], start: str, stop: str) -> list[str]:
    """Extract a half-open range. Missing anchors are a hard error."""
    i = lines.index(start)
    return lines[i:lines.index(stop, i + 1)]


def surface(source: Path) -> list[str]:
    s = statements(source, "surface")
    # Keep TRB's monotone-q bracketing and full positive/negative index creation.
    # For the analytic CBC profile evaluate the centre inside the original cell.
    out = [
        s[0],
        "integer j,k,n1,m1max,m1min,mm1max,m1,jqtest",
        "integer iwaverad,iwaveradp,kpaux,kmaux",
        "real(dp) p0,p1,an1,am1,pkyrhotest,qtest,centre",
        "integer, parameter :: iqminssk=1, ilabel=2, ndel=1, mdel=1, mmin=1",
        "integer :: nmin,nmax,jqmin",
        "nmin=ntor; nmax=ntor; jqmin=jmaxp1-1",
        *section(s, "k=-1", "if (rqmin.gt.0) then"),
        "p0=q0; p1=q0+q1",
        *section(s, "do n1=nmin,nmax,ndel", "if(adwq.eq.-2) then"),
        "centre=sqrt((qtest-q0)/q1)",
        "if (centre < rmin .or. centre > rmax) cycle",
        "if (trb_basis) then",
        s[s.index("pkyrhotest=am1/ar(jqtest)*rhos0")],
        "else",
        "pkyrhotest=am1*rhos0/centre",
        "endif",
        "else",
        "cycle",
        "endif",
        *section(s, "if(pkyrhotest.le.kyrhoscut .and. jqtest.ne.0) then", "kmaxM=k"),
        "kmaxM=k",
        *section(s, "do k=1,kmaxM", "k=kmaxM"),
        "kmax=kmaxbm",
        "end subroutine surface",
    ]
    for old in ("qtst=am1min/an1", "am1min=m1min", "kmin(n1)=k+1", "if (n1.eq.1.and.m1.eq.2) k21=k"):
        out.remove(old)
    out.insert(out.index("rss(k)=r(jqtest)")+1, "if (.not.trb_basis) rss(k)=centre")
    # Original neighbour arithmetic assumes m's are contiguous. Enforce this
    # even if the radial or k_theta cut discards an intermediate harmonic.
    for table, offset in (("kpw", "+1"), ("kmw", "-1")):
        idx = out.index(f"if(nfb({table}(k,iwaverad)).ne.n1) then")
        out[idx] = (f"if(nfb({table}(k,iwaverad))/=n1 .or. "
                    f"mf({table}(k,iwaverad))/=mf(k){offset}) then")
    return out


def wavefunction(source: Path) -> list[str]:
    w = statements(source, "wavefunction")
    # Keep TRB's helical Hermite recursion, physical derivative and quadrature.
    # The p=0 case also uses the cylindrical 1/sqrt(r) factor.
    helical = section(w, "do k=1,kmaxbm,nwaverad", "rdrho(0)=0")
    if helical.pop() != "endif":
        raise ValueError("Unrecognized helical branch in wavefunction.f")
    j = helical.index("wave(j,k+1)=2.*xaux*wave(j,k)")
    helical[j] = "if(nwaverad>1) " + helical[j]
    legacy_width = section(w, "elseif(adwq.eq.-2) then", "elseif(adwq.eq.-3) then")[1:]
    norm = section(w, "do k=1,kmax", "return")
    norm.insert(norm.index("anorm=sqrt(anorm)")+1, "wave_norm(k)=anorm+puny")
    return [
        w[0],
        "integer j,k,iwaverad",
        "real(dp) delwavek,xaux,anorm,margin",
        *section(w, "do j=0,jmaxp1", "profac=1."),
        "if (trb_basis) then",
        *legacy_width,
        "else",
        "margin=sqrt(2._dp*nwaverad-1)+3",
        "do k=1,kmaxbm",
        "delwave(k)=min(rhos0*delwavescale,rss(k)/margin,(1-rss(k))/margin)",
        "enddo",
        "endif",
        *helical,
        *norm,
        "end subroutine wavefunction",
    ]


def t_step(source: Path) -> list[str]:
    t = statements(source, "t_step")
    # Keep the two-stage control flow. The 3+1 branch has neither nonlinear
    # convolutions nor the old pressure-correction history.
    stages = [s for s in t if s.startswith(("delt=", "time=", "call str_flds",
                                            "call evolve_flds", "call evolve_ph"))]
    if len(stages) != 9 or stages.count("call evolve_flds") != 2:
        raise ValueError("Unrecognized RK2 scheme in t_step.f")
    return [t[0], *stages, "end subroutine t_step"]


def generate(source: Path, output: Path) -> None:
    blocks = (surface(source), wavefunction(source), t_step(source))
    with output.open("x", encoding="ascii") as stream:
        for body in blocks:
            stream.write("! Local TRB adaptation. Do not redistribute this build file.\n")
            for line in body:
                while len(line) > 130:
                    split = line.rindex(" ", 1, 128)
                    stream.write(line[:split] + " &\n")
                    line = line[split + 1:]
                stream.write(line + "\n")
