# module for quasipotential Bethe-Salpeter equation
module qBSE
using Distributed, FastGaussQuadrature, StaticArrays, WignerD, LinearAlgebra, Printf, ProgressBars, SharedArrays, ProgressMeter
using ..Xs, ..FR
#*******************************************************************************************
# Structures used
#*******************************************************************************************
#store informations about system 
struct structSys #SYS
    Sys::String # label of system
    kv::Vector{Float64} #momenta of discreting
    wv::Vector{Float64} #weights of discreting
    xv::Vector{Float64} #cos theta of discreting
    wxv::Vector{Float64} #weights of discreting
    d::Vector{Matrix{Float64}} #Wignerd
    pv::Vector{Float64} #phi of discreting
    wpv::Vector{Float64} #weights of discreting
    sp::Vector{Float64} #sin phi
    cp::Vector{Float64} #cos phi
    expphi::Matrix{Complex{Float64}} # exp(iphi)
    ChUA::Symbol  # key for chiral unitary appraoch
    width::Bool #consider the widths of the interacted particles or not
    potential::Symbol # key for PW or noPW potential
    cutoff_type::Symbol # key for cutoff with cut or infity
    cutoff_re_type::Symbol # cutoff type for  constituent particles 
    cutoff_ex_type::Symbol # cutoff type for  exchangess
    cutoff_ex::Float64  # value of cutoff for  exchangess
    FF_ex_type::Int64 #type of form factor  the exchangess
    channel::Dict{String,Int64} # lable of channels
end
# store the information of a interaction
struct structInterAction #IA[]
    Nex::Int64  #total number of exchanges
    key_ex::Vector{String}  #exchange
    J_ex::Vector{Int64}  #J for integral spin, 2J for half  integral spin
    Jh_ex::Vector{Int64} #1 for integral spin, 2 for half  integral spin
    P_ex::Vector{Int64} #parity
    m_ex::Vector{Float64} #mass
    dc::Vector{Int64}  #direct or cross
    Ff::Vector{Float64}  #flavor factors
end
# store the information of a channel.
struct structChannel #CH[] 
    p::Tuple{String,String}  #partilces of channel
    p_name0::Tuple{String,String} #partilces of channel (without charge)
    anti::Tuple{Int64,Int64} #label for antiparticle 
    m::Tuple{Float64,Float64} #particle masses of channel
    J::Tuple{Int64,Int64} #particle spins of channel
    Jh::Tuple{Int64,Int64} #particle  spins of channel
    P::Tuple{Int64,Int64} #particle parities of channel
    cutoff::Float64 #cutoff of channel
    IHb::Int64 # rank of first independent helicity
    IHe::Int64 # rank of last independent helicity
    IHn::Int64 #total number of helicity amplitudes of a channel
    kv::Vector{Float64} #momenta of discreting
    wv::Vector{Float64} #weights of discreting
end
# store the information of an independent helicity for matrix
mutable struct structIndependentHelicity #IH[]
    iCH::Int64 # which channel this independent helicity belongs to 
    hel::Tuple{Int64,Int64} # helicities
    helh::Tuple{Int64,Int64} # fermion or boson
    Dimb::Int64 #the rank of begin dimension in this independent helicities
    Dime::Int64 #the rank of end dimension in this independent helicities
    kon::ComplexF64 # onshell momentum 
end
#------------------------------------------------------------------------------------------
# momenta of partilces of a 2-2 interaction.
mutable struct structMomentum
    i1::SVector{5,ComplexF64} #initial 1
    f1::SVector{5,ComplexF64} #final 1
    i2::SVector{5,ComplexF64}
    f2::SVector{5,ComplexF64}
    q::SVector{5,ComplexF64} #exchange 
    q2::Complex{Float64} # q^2
    qt::Complex{Float64} #
end
# helicities of partilces of a 2-2 interaction.
mutable struct structHelicity #l
    i1::Int64 # intilal 1
    i1h::Int64 #for fermion, the helicity is obtianed by i1/i1h
    f1::Int64
    f1h::Int64
    i2::Int64
    i2h::Int64
    f2::Int64
    f2h::Int64
end
#------------------------------------------------------------------------------------------
# load partilce information
const _TYPE_CACHE = Dict{String,Type}()
function _make_type(header, types)
    key = join(header, "|") * "::" * join(string.(types), "|")
    haskey(_TYPE_CACHE, key) && return _TYPE_CACHE[key]

    name = gensym(:Particle)
    fields = [Expr(:(::), Symbol(h), t) for (h, t) in zip(header, types)]
    Core.eval(@__MODULE__, :(mutable struct $name
        ;$(fields...);
    end))
    T = Core.eval(@__MODULE__, name)
    _TYPE_CACHE[key] = T
    return T
end
@inline _infer_one(v) =
    tryparse(Int, v) !== nothing ? Int :
    tryparse(Float64, v) !== nothing ? Float64 : String

function particles!(filename::String)
    if isdefined(@__MODULE__, :p)
        return p
    end
    lines = readlines(filename)
    isempty(lines) && error("empty file: $filename")

    header = String.(split(lines[1]))
    ncol = length(header)

    i0 = findfirst(l -> !isempty(strip(l)), @view lines[2:end])
    i0 === nothing && error("no data in $filename")
    row0 = i0 + 1

    parts0 = String.(split(lines[row0]))
    types = [_infer_one(parts0[j]) for j in 1:ncol]
    T = _make_type(header, types)

    # ★ 用 invokelatest 构造 Dict{String,T}
    d = Base.invokelatest(Dict{String,T})

    for line in @view lines[row0:end]
        isempty(strip(line)) && continue
        parts = String.(split(line))
        length(parts) == ncol || continue
        vals = [types[j] === String ? parts[j] : parse(types[j], parts[j]) for j in 1:ncol]

        # ★ 用 invokelatest 调用新类型的构造函数
        d[parts[1]] = Base.invokelatest(T, vals...)
    end

    # 注入模块本地 const p
    if isdefined(@__MODULE__, :p)
        error("qBSE.p 已定义。如需重新加载请重启 Julia 会话。")
    end
    Core.eval(@__MODULE__, :(const p = $d))
    return d
end
#*******************************************************************************************
# qBSE
#*******************************************************************************************
#  Prepare
# prepare workspace. -> res  (used in res).  The output will flow to -> res0 -> VGI ->workspace ...
function print_config(config)
    params = [
        (:ChUA, :off),
        (:potential, :noPW),
        (:cutoff_type, :infty),
        (:cutoff_re_type, :Lambda),
        (:cutoff_ex_type, :Lambda),
        (:cutoff_ex, 0.0),
        (:FF_ex_type, 3)
    ]

    # 辅助函数：获取值并判断是否为默认
    function get_and_flag(dict, key, default)
        if haskey(dict, key)
            return dict[key], false   # false 表示非默认
        else
            return default, true      # true 表示使用了默认值
        end
    end

    fmt_val(v, is_default) = v isa AbstractFloat ?
                             string(round(v, digits=6)) * (is_default ? "*" : "") :
                             string(v) * (is_default ? "*" : "")

    println(repeat('-', 90))
    println(rpad("Configuration", 20) * rpad("Value", 18) * " | " *
        rpad("Configuration", 20) * rpad("Value", 18))
    println(repeat('-', 90))

    for i in 1:2:length(params)
        key1, default1 = params[i]
        val1, isdef1 = get_and_flag(config, key1, default1)
        str1 = fmt_val(val1, isdef1)

        if i+1 <= length(params)
            key2, default2 = params[i+1]
            val2, isdef2 = get_and_flag(config, key2, default2)
            str2 = fmt_val(val2, isdef2)
        else
            key2 = ""
            str2 = ""
        end

        println(rpad(string(key1), 20) * rpad(str1, 18) * " | " *
            rpad(string(key2), 20) * rpad(str2, 18))
    end

    println(repeat('-', 90))
    println("* indicates value was not provided in config, using default.")
end
function preprocessing(Sys, qn, channels, Ff, config, Np, Nx, Nphi, showInfo)

    #store the channel information, interaction information in CH,IH,IA
    CH = structChannel[]
    IH = structIndependentHelicity[]
    Nih, Nc = 1, 1
    channel_dict = Dict{String,Int64}()
    # generate Gauss–Legendre nodes and weights in[-1, 1]  
    nodes, weights = gausslegendre(Np)
    for channel in channels
        p1, p2 = split(channel[1], ":")
        channel_dict[channel[1]] = Nc
        anti1, anti2 = p[p1].anti, p[p2].anti
        m1, m2 = p[p1].m, p[p2].m
        J1, J2 = p[p1].J, p[p2].J
        Jh1, Jh2 = p[p1].Jh, p[p2].Jh
        P1, P2 = p[p1].P, p[p2].P
        IHn = 0
        #independent helicities
        Nih0 = Nih
        IH0 = Vector{structIndependentHelicity}()
        if get(config, :potential, :noPW)==:noPW
            for i1 in (-J1):Jh1:J1
                for i2 in (-J2):Jh2:J2

                    Jh = 1.0
                    if Jh1 == 1 && Jh2 == 2 || Jh1 == 2 && Jh2 == 1
                        Jh = 2.0
                    end
                    if abs(float(i1) / float(Jh1) - float(i2) / float(Jh2)) <= float(qn.J) / float(qn.Jh) + 0.01

                        lind = 1
                        for i3 in 1:(Nih-Nih0) #Nih0:(Nih-1)
                            if IH0[i3].hel[1] == -i1 && IH0[i3].hel[2] == -i2
                                lind = 0
                                break
                            end
                        end
                        if lind == 1
                            push!(IH0, structIndependentHelicity(Nc, (i1, i2), (Jh1, Jh2), 0, 0, 0.0im))

                            Nih += 1
                            IHn += 1
                        end
                    end
                end
            end
        else
            push!(IH0, structIndependentHelicity(Nc, (1, 1), (Jh1, Jh2), 0, 0, 0.0im))
            Nih += 1
            IHn += 1
        end
        Nc += 1
        #channel information
        # [0, cutoff] to [-1, 1]
        kv = (1.0 .+ nodes) .* (channel[2] / 2.)
        wv = weights .* (channel[2] / 2.)
        CH0 = structChannel(
            (p1, p2),
            (p[p1].name0, p[p2].name0),
            (anti1, anti2),
            (m1, m2),
            (J1, J2),
            (Jh1, Jh2),
            (P1, P2),
            channel[2],
            Nih0,
            Nih0 + IHn - 1,
            IHn, kv, wv
        )

        push!(CH, deepcopy(CH0))
        append!(IH, deepcopy(IH0))
    end


    Nc -= 1
    Nih -= 1

    # interaction information.
    default_empty = structInterAction(0, [], [], [], [], [], [], [])
    IA = fill(default_empty, Nc, Nc)
    for i1 in 1:Nc
        for i2 in 1:Nc
            chname = "$(CH[i1].p[1]):$(CH[i1].p[2])-->$(CH[i2].p[1]):$(CH[i2].p[2])"
            if haskey(Ff, chname) == true
                Nex = length(Ff[chname])
                IA0 = structInterAction(
                    Nex,
                    [Ff[chname][i][1][1] for i in 1:Nex],  #key
                    [p[Ff[chname][i][1][1]].J for i in 1:Nex],  #J
                    [p[Ff[chname][i][1][1]].Jh for i in 1:Nex],  #Jh
                    [p[Ff[chname][i][1][1]].P for i in 1:Nex],  #P
                    [p[Ff[chname][i][1][1]].m for i in 1:Nex],  #m
                    [Ff[chname][i][1][2] for i in 1:Nex],  #dc
                    [Ff[chname][i][2] for i in 1:Nex]     #Ff
                )

                IA[i1, i2] = IA0
                IA[i2, i1] = IA0
            end

        end
    end

    # [0, infty] to [0, π/2]
    k0 = (nodes .+ 1.0) .* (π / 4.)
    w0 = (π / 4.) * weights
    kv = tan.(k0)
    wv = w0 ./ (cos.(k0) .^ 2)

    xv, wxv = gausslegendre(Nx)
    wd = [wignerd(qn.J / qn.Jh, acos(xv[i])) for i in 1:Nx]

    pv, wpv = gausslegendre(Nphi)
    pv = pi .* (pv .+ 1.0)   # to [0, 2π]
    wpv = wpv .* pi
    sp = sin.(pv)
    cp = cos.(pv)
    expphi = [exp(-im * pv[i] * (iM - 1 - qn.J / qn.Jh)) for iM in 1:(2*qn.J/qn.Jh+1), i in 1:Nphi]

    SYS = structSys(Sys, kv, wv, xv, wxv, wd, pv, wpv, sp, cp, expphi,
        get(config, :ChUA, :off),
        get(config, :width, false),
        get(config, :potential, :noPW),
        get(config, :cutoff_type, :infty),
        get(config, :cutoff_re_type, :Lambda),
        get(config, :cutoff_ex_type, :Lambda),
        get(config, :cutoff_ex, 0.0),
        get(config, :FF_ex_type, 3),
        channel_dict)
    if showInfo==true
        print_config(config)
    end

    return SYS, IA, CH, IH
end
# generate the workspace. -> VGI, 
function workSpace(Ec, lRm, Np, SYS, CH, IH)

    Ec += Complex{Float64}(0.0, 1e-15)

    Nih = length(IH)
    ChUA=SYS.ChUA
    # 先计算总维度 Nt
    Nt = 0
    for i1 in 1:Nih
        if ChUA!=:off
            Nt+=1
        else
            mass1 = p[CH[IH[i1].iCH].p[1]].m
            mass2 = p[CH[IH[i1].iCH].p[2]].m

            lRm0 = isa(lRm, Int) ? lRm : lRm[IH[i1].iCH]
            temp = real(Ec) < (mass1 + mass2) && real(Ec)>abs(mass1-mass2)
            Rm = !((lRm0 == 0 || lRm0 == 1) && temp)

            Nt += Rm ? (Np + 1) : Np
        end
    end

    # 预分配 3×Nt 矩阵
    Dim = zeros(Int, 3, Nt)

    # 第二遍真正填充
    Nt_count = 0

    for i1 in 1:Nih
        if ChUA!==:off
            IH[i1].Dimb = i1 # In ChUA, no descreted momenta 
            IH[i1].Dime = i1
            Dim[1, i1] = i1
            Dim[2, i1] = 1
            Dim[3, i1] = 1 # onshell
            mass1 = p[CH[IH[i1].iCH].p[1]].m
            mass2 = p[CH[IH[i1].iCH].p[2]].m
            IH[i1].kon = sqrt((Ec^2 - (mass1 + mass2)^2) *
                (Ec^2 - (mass1 - mass2)^2)) / (2.0 * Ec)
        else
            IH[i1].Dimb = Nt_count + 1

            mass1 = p[CH[IH[i1].iCH].p[1]].m
            mass2 = p[CH[IH[i1].iCH].p[2]].m

            lRm0 = isa(lRm, Int) ? lRm : lRm[IH[i1].iCH]
            temp = real(Ec) < (mass1 + mass2)&&real(Ec)>abs(mass1-mass2)
            Rm = !((lRm0 == 0 || lRm0 == 1) && temp)

            if Rm
                # Np 个 offshell
                for idim in 1:Np
                    Nt_count += 1
                    Dim[1, Nt_count] = i1
                    Dim[2, Nt_count] = idim
                    Dim[3, Nt_count] = 0
                end

                # onshell
                Nt_count += 1
                Dim[1, Nt_count] = i1
                Dim[2, Nt_count] = Np + 1
                Dim[3, Nt_count] = 1

            else
                for idim in 1:Np
                    Nt_count += 1
                    Dim[1, Nt_count] = i1
                    Dim[2, Nt_count] = idim
                    Dim[3, Nt_count] = 0
                end
            end
            kon = sqrt((Ec^2 - (mass1 + mass2)^2) *
                (Ec^2 - (mass1 - mass2)^2)) / (2.0 * Ec)
            IH[i1].kon = kon
            IH[i1].Dime = Nt_count
        end
    end

    return SYS, IH, Dim
end
#------------------------------------------------------------------------------------------
# Potential kernel 
# Form factor. ->fV
function FFre(k, cutoffi, cutofff; cutoff_re_type=:Lambda, CHi=nothing, CHf=nothing, key_ex="V")

    if cutoff_re_type == :alpha_light
        cutoffi = CHi.m[1] + 0.22 * cutoffi
        cutofff = CHf.m[1] + 0.22 * cutofff
    elseif cutoff_re_type == :alpha
        cutoffi = p[key_ex].m + 0.22 * cutoffi
        cutofff = p[key_ex].m + 0.22 * cutofff
    end

    FFre = 0.0 + 0im #form factor for constituent particles

    mi1 = real(k.i1[5])
    mf1 = real(k.f1[5])
    mi2 = real(k.i2[5])
    mf2 = real(k.f2[5])
    if mi1 <= mi2
        FFre += -(mi1^2 - k.i1 * k.i1)^2 / cutoffi^4
    end
    if mi1 > mi2
        FFre += -(mi2^2 - k.i2 * k.i2)^2 / cutoffi^4
    end
    if mf1 <= mf2
        FFre += -(mf1^2 - k.f1 * k.f1)^2 / cutofff^4
    end
    if mf1 > mf2
        FFre += -(mf2^2 - k.f2 * k.f2)^2 / cutofff^4
    end

    return exp(FFre)

end
function propFFex(k, key_ex, cutoff; cutoff_ex_type=:Lambda, FF_ex_type=3)

    m = p[key_ex].m

    if cutoff_ex_type == :alpha
        cutoff = m + 0.22 * cutoff
    end

    prop = 1.0 + 0im #propagator
    FFex = 1.0 + 0im #form factor for exchanged particles
    if key_ex != "V" #not contact interaction
        prop *= (1.0 + 0im) / (k.q2 - ComplexF64(m^2))
        if FF_ex_type == 1
            FFex *= ((cutoff^2 - m^2) / (cutoff^2 - k.q2))^2  #type 1
        elseif FF_ex_type == 2
            FFex *= (cutoff^4 / ((m^2 - k.q2)^2 + cutoff^4))^2 #type 2
        elseif FF_ex_type == 3
            FFex *= exp(-2.0 * (m^2 - k.q2)^2 / cutoff^4)
        elseif FF_ex_type == 4
            FFex *= ((cutoff^4 + (k.qt - m^2)^2 / 4) / ((k.q2 - (qt + m^2) / 2)^2 + cutoff^4))^2
        elseif FF_ex_type == 5
            FFex *= (cutoff^2 / (cutoff^2 - k.q2))^2  #type 1
        elseif FF_ex_type == 6
            FFex *= exp(-(m^2 - k.q2)^2 / cutoff^4)
        end
    end

    return prop * FFex

end
# Define interaction potentials. ->kernel
# 内联定义处理函数
@inline function get_pol(J, Jh, k, l; star=false, bar=false)
    eps0 = @SVector zeros(ComplexF64, 5)
    U0 = @SVector zeros(ComplexF64, 4)
    U30 = SVector{5}(U0 for _ in 1:5)
    if J == 0
        (eps=eps0, U=U0, U3=U30)
    elseif J == 1 && Jh == 1
        (eps=FR.eps(k, l, star=star), U=U0, U3=U30)
    elseif J == 1 && Jh == 2
        (eps=eps0, U=FR.U(k, l, bar=bar), U3=U30)
    elseif J == 3 && Jh == 2
        (eps=eps0, U=U0, U3=FR.U3(k, l; bar=bar))
    else
        error("Spin $(J)/$(Jh) handling is pending implementation")
    end
end
function fV(Ec, k, l, SYS, IA0, CHf, CHi, VVertex)
    """
    Arguments:
       k: momenta (4-vectors for initial/final states)
       l: helicities of particles
       SYS: system identifier (e.g., "KN" for kaon-nucleon)
       IA0: interaction amplitude object containing coupling info
       CHf, CHi: final and initial channel objects (contain cutoff parameters)
    """
    fV = 0.
    # 一次性计算所有极化向量
    pol_f1, pol_f2, pol_i1, pol_i2 =
        get_pol(CHf.J[1], CHf.Jh[1], k.f1, l.f1; star=true, bar=true),  # pol_f1
        get_pol(CHf.J[2], CHf.Jh[2], k.f2, l.f2; star=true, bar=true),  # pol_f2
        get_pol(CHi.J[1], CHi.Jh[1], k.i1, l.i1),            # pol_i1
        get_pol(CHi.J[2], CHi.Jh[2], k.i2, l.i2)            # pol_i2
    cutoffi, cutofff = CHi.cutoff, CHf.cutoff
    KerV = 0.0  # Initialize kernel potential
    FF=1.0
    for le in 1:IA0.Nex  # Loop over all exchanged particles
        key_ex = IA0.key_ex[le]  # Name of exchanged particle
        if key_ex == "V"

            # Calculate potential contribution:
            # Compute propagator with form factor
            if SYS.ChUA==:off && SYS.cutoff_type==:infty && SYS.potential==:noPW
                FF = qBSE.FFre(k, cutoffi, cutofff, cutoff_re_type=SYS.cutoff_re_type, CHi=CHi, CHf=CHf)
            end
            KerV = VVertex(Ec, k, pol_f1, pol_f2, pol_i1, pol_i2, SYS, CHi, CHf,) * IA0.Ff[1] * FF

        else
            J_ex, Jh_ex, m_ex = p[key_ex].J, p[key_ex].Jh, p[key_ex].m  # Quantum numbers and mass

            if IA0.dc[le] == 1  # Direct diagram
                vertex_if1 = (CHi.p[1], CHf.p[1]) # Vertex 1 name (e.g., (:D,:D))
                vertex_if2 = (CHi.p[2], CHf.p[2]) # Vertex 2 name
                k1i, k1f, k2i, k2f = k.i1, k.f1, k.i2, k.f2  # Momenta assignment
                m1i, m1f, m2i, m2f = CHi.m[1], CHf.m[1], CHi.m[2], CHf.m[2]  # Masses
                pol_1i, pol_1f, pol_2i, pol_2f = pol_i1, pol_f1, pol_i2, pol_f2  # Polarizations

            elseif IA0.dc[le] == 2  # Crossed diagram
                vertex_if1 = (CHi.p[1], CHf.p[2]) # Vertex 1 name (e.g., (:D,:D))
                vertex_if2 = (CHi.p[2], CHf.p[1])# Vertex 2 name
                k1i, k2f, k2i, k1f = k.i1, k.f1, k.i2, k.f2  # Crossed momenta
                m1i, m2f, m2i, m1f = CHi.m[1], CHf.m[1], CHi.m[2], CHf.m[2]  # Crossed masses
                pol_1i, pol_2f, pol_2i, pol_1f = pol_i1, pol_f1, pol_i2, pol_f2  # Crossed polarizations
            end
            k.q = k2f - k2i  # Momentum transfer
            k.q2 = -abs(k.q * k.q)  # Squared momentum transfer
            # Calculate vertices (both vector and scalar parts)
            # Here the q is from upper vertex 1 to lower vertex 2 hence a minus sign appears in Vertex 1 for q
            Ver1V, Ver1S = VVertex(k1i, m1i, pol_1i, k1f, m1f, pol_1f, -k.q, vertex_if1, key_ex, m_ex, anti=CHi.anti[1] | CHf.anti[1])
            Ver2V, Ver2S = VVertex(k2i, m2i, pol_2i, k2f, m2f, pol_2f, k.q, vertex_if2, key_ex, m_ex, anti=CHi.anti[2] | CHf.anti[2])

            # Compute propagator with form factor
            if SYS.ChUA==:off && SYS.cutoff_type==:infty && SYS.potential==:noPW
                FF = FFre(k, cutoffi, cutofff, cutoff_re_type=SYS.cutoff_re_type, key_ex=key_ex)
            end
            FFe = propFFex(k, key_ex, SYS.cutoff_ex, cutoff_ex_type=SYS.cutoff_ex_type, FF_ex_type=SYS.FF_ex_type)*FF

            if J_ex == 0  # Scalar/pseudoscalar exchange
                KerV -= Ver1S * Ver2S * IA0.Ff[le] * FFe  # Scalar-scalar potential
            end

            if J_ex == 1 && Jh_ex == 1  # Vector exchange
                # Full vector propagator with current conservation term
                KerV += ((Ver1V * Ver2V) - (Ver1V * k.q) * (Ver2V * k.q) / m_ex^2) * IA0.Ff[le] * FFe
            end
        end

        fV = KerV  # Set final potential value
    end

    return fV  # Return computed potential
end

#potential kernel. -> VGI
function kernel(kf, ki, Ec, qn, SYS, IA, CH, IHf, IHi, VVertex)::ComplexF64 # Calculating kernel
    ichi = IHi.iCH # channel
    ichf = IHf.iCH
    IA0 = IA[ichf, ichi]
    CHi = CH[ichi]
    CHf = CH[ichf]
    if IA[ichi, ichf].Nex == 0 # no exchange, returen 0
        return 0 + 0im
    end

    mi1, mi2 = CHi.m[1], CHi.m[2]
    mf1, mf2 = CHf.m[1], CHf.m[2]

    Ei1, Ei2 = sqrt(ki^2 + mi1^2), sqrt(ki^2 + mi2^2)
    Ef1, Ef2 = sqrt(kf^2 + mf1^2), sqrt(kf^2 + mf2^2)

    ki10, ki20, qti = (mi1 <= mi2) ? (Ec - Ei2, Ei2, mi2) : (Ei1, Ec - Ei1, Ec - mi1)
    kf10, kf20, qtf = (mf1 <= mf2) ? (Ec - Ef2, Ef2, mf2) : (Ef1, Ec - Ef1, Ec - mf1)

    qt = (qti - qtf)^2 + 0im

    l = structHelicity(  #helicities
        IHi.hel[1], IHi.helh[1],
        IHf.hel[1], IHf.helh[1],
        IHi.hel[2], IHi.helh[2],
        IHf.hel[2], IHf.helh[2]
    )


    if SYS.potential==:noPW
        eta = CHi.P[1] * CHi.P[2] * qn.P *
            (-1)^(qn.J / qn.Jh - CHi.J[1] / CHi.Jh[1] - CHi.J[2] / CHi.Jh[2])
        lJJ = qn.J / qn.Jh
        l21i = -l.i2 / l.i2h + l.i1 / l.i1h
        l21f = l.f2 / l.f2h - l.f1 / l.f1h
        lf = Int64(lJJ + l21f) + 1
        ndx = length(SYS.xv)
        Ker0 = 0 + 0im
        for i in 1:ndx
            x = SYS.xv[i]
            sqrt1_x2 = sqrt(1 - x^2)

            ki1 = @SVector [0.0 + 0im, 0.0 + 0im, -ki + 0im, ki10 + 0im, mi1 + 0im]
            kf1 = @SVector [-kf * sqrt1_x2 + 0im, 0.0 + 0im, -kf * x + 0im, kf10 + 0im, mf1 + 0im]
            ki2 = @SVector [0.0 + 0im, 0.0 + 0im, ki + 0im, ki20 + 0im, mi2 + 0im]
            kf2 = @SVector [kf * sqrt1_x2 + 0im, 0.0 + 0im, kf * x + 0im, kf20 + 0im, mf2 + 0im]


            q = kf2 - ki2
            q2 = q * q
            k = structMomentum(ki1, kf1, ki2, kf2, q, q2, qt)

            l.f1, l.i2 = -l.f1, -l.i2  #helicity to spin and the minus for fixed parity
            Kerm1 = fV(Ec, k, l, SYS, IA0, CHf, CHi, VVertex) * SYS.d[i][Int64(lJJ+l21i)+1, lf] * eta
            l.f1, l.i2 = -l.f1, -l.i2
            l.i1, l.f1 = -l.i1, -l.f1
            Kerp1 = fV(Ec, k, l, SYS, IA0, CHf, CHi, VVertex) * SYS.d[i][Int64(lJJ-l21i)+1, lf]
            l.i1, l.f1 = -l.i1, -l.f1
            Ker0 += (Kerp1 + Kerm1) * SYS.wxv[i]
            #@show i,Ker0
        end

        kernel = Ker0 * 2pi
        if l.f1 == 0 && l.f2 == 0  ## factors from fixed parity 
            kernel /= sqrt(2.0)
        end
        if l.i1 == 0 && l.i2 == 0
            kernel /= sqrt(2.0)
        end
    elseif SYS.potential==:PW
        ki1 = @SVector [0.0 + 0im, 0.0 + 0im, -ki + 0im, ki10 + 0im, mi1 + 0im]
        kf1 = @SVector [0.0 + 0im, 0.0 + 0im, -kf + 0im, kf10 + 0im, mf1 + 0im]
        ki2 = @SVector [0.0 + 0im, 0.0 + 0im, ki + 0im, ki20 + 0im, mi2 + 0im]
        kf2 = @SVector [0.0 + 0im, 0.0 + 0im, kf + 0im, kf20 + 0im, mf2 + 0im]
        q = kf2 - ki2
        q2 = q * q
        k = structMomentum(ki1, kf1, ki2, kf2, q, q2, qt)
        kernel=fV(Ec, k, l, SYS, IA0, CHf, CHi, VVertex)*4*pi
    end
    return kernel
end
#------------------------------------------------------------------------------------------
#propagator. -> VGI
function propagator(k, kv, w, wv, Ec, Np, CH, IH0, Dimo, lRm, cutoff_type)
    propagator = Complex{Float64}(0, 0)
    ich = IH0.iCH
    CH0 = CH[ich]
    mi1, mi2 = CH0.m[1], CH0.m[2]
    lRm0 = isa(lRm, Int) ? lRm :
           isa(lRm, Tuple{Vararg{Int}}) ? lRm[ich] :
           error("lRm should be Int or Tuple{Vararg{Int}}")
    if lRm0 == 0
        if real(Ec) > (mi1 + mi2)
            lRm0=2
        else
            lRm0=1
        end
    end

    pi3=(2.0*pi)^3
    # For off-momenta
    if Dimo == 0
        cE1, cE2 = sqrt(k^2 + mi1^2), sqrt(k^2 + mi2^2)
        denominator = (mi1 <= mi2) ? 2 * cE2 * ((Ec - cE2)^2 - cE1^2) : 2 * cE1 * ((Ec - cE1)^2 - cE2^2)
        propagator = k^2 * w / pi3 / denominator
        #@show Ec, k^2, konc, denominator
    end
    # For on-shell
    if Dimo == 1
        delta1 = Ec^2 - (mi1 + mi2)^2
        delta2 = Ec^2 - (mi2 - mi1)^2
        konc = sqrt(delta1 * delta2) / (2 * Ec)
        if imag(konc) < 0
            konc=-konc
        end
        factor = konc / (4.0 * pi3 * Ec)
        if real(Ec)>mi1+mi2 || real(Ec)<abs(mi1-mi2)
            intp=0.0im
            for i3 in 1:Np
                intp += wv[i3] / (kv[i3]^2 - konc^2)
            end
            intp*=2.0*konc
            if cutoff_type==:cut
                intp+=log((CH0.cutoff+konc)/(CH0.cutoff-konc))
            end
            propagator += intp*factor
            propagator -= factor * pi * 1.0im #* Rm
        end
        if lRm0==2
            propagator += factor * pi * 2.0im
        end
    end
    # Compute mi2p2 based on helicity conditions
    mi2p2 = (IH0.helh[1] == 2) ? 2.0 * mi1 : 1.0
    mi2p2 *= (IH0.helh[2] == 2) ? 2.0 * mi2 : 1.0
    propagator*=mi2p2
    return propagator
end
function G0(Ec, E1, E2, ChUA)
    if ChUA==:qBSE
        return 0.5 / (E2*((Ec-E2)^2-E1^2))
    elseif ChUA==:oset1405
        return 0.25 / (E2 * E1 * (Ec-E1-E2))
    elseif ChUA==:oset980 || ChUA==:osetPV
        return 0.5*(E1+E2) / (E2 * E1 * (Ec^2-(E1+E2)^2))
    end
end
function propagator_ChUA0(kv, wv, Ec, Np, CH, IH0, lRm, cutoff_type, ChUA)
    propagator = Complex{Float64}(0, 0)
    ich = IH0.iCH
    CH0 = CH[ich]
    mi1, mi2 = CH0.m[1], CH0.m[2]

    lRm0 = isa(lRm, Int) ? lRm :
           isa(lRm, Tuple{Vararg{Int}}) ? lRm[ich] :
           error("lRm should be Int or Tuple{Vararg{Int}}")
    if lRm0 == 0
        if real(Ec) > (mi1 + mi2)
            lRm0=2
        end
    end
    # Compute mi2p2 based on helicity conditions
    pi3 = (2 * pi)^3
    mi1_sq = mi1^2
    mi2_sq = mi2^2
    mi1_le_mi2 = mi1 <= mi2
    cE2 = sqrt.(kv .^ 2 .+ mi2_sq)
    cE1 = sqrt.(kv .^ 2 .+ mi1_sq)

    if cutoff_type == :infty
        cutoffi = mi1 + 0.22 * CH0.cutoff
        cutoffi4 = cutoffi^4
        if mi1_le_mi2
            k2 = (Ec .- cE2) .^ 2 .- kv .^ 2
            FFre = exp.(-2.0 .* (mi1_sq .- k2) .^ 2 ./ cutoffi4)
        else
            k2 = (Ec .- cE1) .^ 2 .- kv .^ 2
            FFre = exp.(-2.0 .* (mi2_sq .- k2) .^ 2 ./ cutoffi4)
        end
    else
        FFre = fill(1.0 + 0.0im, Np)
    end

    for i in 1:Np
        k = kv[i]
        w = wv[i]
        G0val=0.0im
        if ChUA==:qBSE
            if mi1_le_mi2
                G0val=G0(Ec, cE1[i], cE2[i], ChUA)
            else
                G0val=G0(Ec, cE2[i], cE1[i], ChUA)
            end
        else
            G0val=G0(Ec, cE1[i], cE2[i], ChUA)
        end
        propagator += k^2 * w / pi3 * G0val * FFre[i]
    end

    delta1 = Ec^2 - (mi1 + mi2)^2
    delta2 = Ec^2 - (mi2 - mi1)^2
    konc=sqrt(delta1 * delta2) / (2 * Ec)
    if imag(konc) < 0
        konc=-konc
    end
    factor = konc / (4.0 * pi3 * Ec)

    if real(Ec)>mi1+mi2 || (ChUA==:qBSE && real(Ec)<abs(mi1-mi2))
        intp=0.0im
        for i3 in 1:Np
            intp += wv[i3] / (kv[i3]^2 - konc^2)
        end
        intp*=2.0*konc
        if cutoff_type==:cut
            intp+=log((CH0.cutoff+konc)/(CH0.cutoff-konc))
        end
        propagator += intp*factor
        propagator -= factor * pi * 1.0im
    end
    # 2. For on-shell
    if lRm0==2
        propagator += factor * pi * 2.0im
    end
    if ChUA==:osetPV
        propagator*=(1.0+1.0/3.0*konc^2/mi2^2)
    end

    mi2p2 = (IH0.helh[1] == 2) ? 2.0 * mi1 : 1.0
    mi2p2 *= (IH0.helh[2] == 2) ? 2.0 * mi2 : 1.0
    return propagator*mi2p2
end

function propagator_ChUA(kv, wv, Ec, Np, CH, IH0, lRm, cutoff_type, ChUA, width)
    propagator = Complex{Float64}(0, 0)
    ich = IH0.iCH
    CH0 = CH[ich]
    mi1, mi2 = CH0.m[1], CH0.m[2]

    lRm0 = isa(lRm, Int) ? lRm :
           isa(lRm, Tuple{Vararg{Int}}) ? lRm[ich] :
           error("lRm should be Int or Tuple{Vararg{Int}}")
    if lRm0 == 0
        if real(Ec) > (mi1 + mi2)
            lRm0=2
        end
    end
    # Compute mi2p2 based on helicity conditions
    pi3 = (2 * pi)^3
    mi1_sq = mi1^2
    mi2_sq = mi2^2
    if width
        Gi1, Gi2 = p[CH0.p[1]].G, p[CH0.p[2]].G
        mi1_sq = mi1^2 + 1im * mi1 * Gi1
        mi2_sq = mi2^2 + 1im * mi2 * Gi2
    end

    mi1_le_mi2 = mi1 <= mi2
    cE2 = sqrt.(kv .^ 2 .+ mi2_sq)
    cE1 = sqrt.(kv .^ 2 .+ mi1_sq)

    if cutoff_type == :infty
        cutoffi = mi1 + 0.22 * CH0.cutoff
        cutoffi4 = cutoffi^4
        if mi1_le_mi2
            k2 = (Ec .- cE2) .^ 2 .- kv .^ 2
            FFre = exp.(-2.0 .* (mi1_sq .- k2) .^ 2 ./ cutoffi4)
        else
            k2 = (Ec .- cE1) .^ 2 .- kv .^ 2
            FFre = exp.(-2.0 .* (mi2_sq .- k2) .^ 2 ./ cutoffi4)
        end
    else
        FFre = fill(1.0 + 0.0im, Np)
    end

    for i in 1:Np
        k = kv[i]
        w = wv[i]
        G0val=0.0im
        if ChUA==:qBSE
            if mi1_le_mi2
                G0val=G0(Ec, cE1[i], cE2[i], ChUA)
            else
                G0val=G0(Ec, cE2[i], cE1[i], ChUA)
            end
        else
            G0val=G0(Ec, cE1[i], cE2[i], ChUA)
        end
        propagator += k^2 * w / pi3 * G0val * FFre[i]
    end

    delta=Ec^4+(mi2_sq - mi1_sq)^2-2.0*Ec^2*(mi2_sq + mi1_sq)
    konc=sqrt(delta) / (2 * Ec)
    if imag(konc) < 0 && !width
        konc=-konc
    end
    factor = konc / (4.0 * pi3 * Ec)

    if real(Ec)>mi1+mi2 || (ChUA==:qBSE && real(Ec)<mi1-mi2)
        intp=0.0im
        for i3 in 1:Np
            intp += wv[i3] / (kv[i3]^2 - konc^2)
        end
        intp*=2.0*konc
        if cutoff_type==:cut
            intp+=log((CH0.cutoff+konc)/(CH0.cutoff-konc))
        end
        propagator += intp*factor
        propagator -= factor * pi * 1.0im
    end
    # 2. For on-shell
    if lRm0==2
        propagator += factor * pi * 2.0im
    end
    if ChUA==:osetPV
        propagator*=(1.0+1.0/3.0*konc^2/mi2^2)
    end

    mi2p2 = (IH0.helh[1] == 2) ? 2.0 * mi1 : 1.0
    mi2p2 *= (IH0.helh[2] == 2) ? 2.0 * mi2 : 1.0
    return propagator*mi2p2
end



#------------------------------------------------------------------------------------------
# calculate V G I  -> res0
function fVGI(Ec, qn, SYS, IA, CH, IH, VVertex, lRm)
    # Determine the dimension of the work matrix. 
    Np = length(SYS.kv)
    SYS, IH, Dim, = workSpace(Ec, lRm, Np, SYS, CH, IH)
    Nt = size(Dim, 2)
    cutoff_type=SYS.cutoff_type
    ChUA=SYS.ChUA
    # Initialize matrices
    Vc = zeros(Complex{Float64}, Nt, Nt)
    Gc = zeros(Complex{Float64}, Nt, Nt)
    II = zeros(Float64, Nt, Nt)

    if ChUA!=:off
        for i_f in 1:Nt
            IHf = IH[i_f]
            kf = IHf.kon
            for i_i in i_f:Nt
                IHi = IH[i_i]
                ki = IHi.kon
                # Compute Vc for upper triangular part
                Vc[i_f, i_i] = kernel(kf, ki, Ec, qn, SYS, IA, CH, IHf, IHi, VVertex)::ComplexF64
                # Compute Gc and II only on the diagonal
                if i_i == i_f
                    if cutoff_type == :infty
                        kv, wv = SYS.kv, SYS.wv
                    elseif cutoff_type == :cut
                        CH0 = CH[IHi.iCH]
                        kv, wv = CH0.kv, CH0.wv
                    end
                    Gc[i_f, i_i] = propagator_ChUA(kv, wv, Ec, Np, CH, IHf, lRm, cutoff_type, ChUA, SYS.width)
                    II[i_f, i_i] = 1.0
                end
            end

        end
    else
        temp=0.0+0.0im
        for i_f in 1:Nt
            IHf = IH[Dim[1, i_f]]
            if SYS.potential==:PW
                kf = IHf.kon
            else
                if Dim[3, i_f] == 1
                    kf = IHf.kon
                else
                    if cutoff_type == :infty
                        kf = real(SYS.kv[Dim[2, i_f]])
                    elseif cutoff_type == :cut
                        CH0 = CH[IHf.iCH]
                        kf = real(CH0.kv[Dim[2, i_f]])
                    else
                        error("Unsupported cutoff_type")
                    end
                end
            end

            for i_i in i_f:Nt
                IHi = IH[Dim[1, i_i]]
                if SYS.potential==:PW
                    ki = IHi.kon
                else
                    if Dim[3, i_i] == 1
                        ki = IHi.kon
                    else
                        if cutoff_type == :infty
                            ki = real(SYS.kv[Dim[2, i_i]])
                        elseif cutoff_type == :cut
                            CH0 = CH[IHi.iCH]
                            ki = real(CH0.kv[Dim[2, i_i]])
                        else
                            error("Unsupported cutoff_type")
                        end
                    end
                end
                # Compute Vc for upper triangular part
                if SYS.potential==:PW
                    if i_i-IHi.Dimb==i_f-IHf.Dimb
                        Vc[i_f, i_i] = kernel(kf, ki, Ec, qn, SYS, IA, CH, IHf, IHi, VVertex)::ComplexF64
                    end
                else
                    Vc[i_f, i_i] = kernel(kf, ki, Ec, qn, SYS, IA, CH, IHf, IHi, VVertex)::ComplexF64
                end
                # Compute Gc and II only on the diagonal
                if i_i == i_f
                    if SYS.potential==:PW
                        if i_f==IHf.Dimb
                            prop=0.0+0.0im
                            for i in IHf.Dimb:IHf.Dime
                                if SYS.cutoff_type == :infty
                                    kv, wv = SYS.kv, SYS.wv
                                elseif SYS.cutoff_type == :cut
                                    CH0 = CH[IHf.iCH]
                                    kv, wv = CH0.kv, CH0.wv
                                end
                                if Dim[3, i] == 1
                                    kf = IHf.kon
                                else
                                    if cutoff_type == :infty
                                        kf = real(SYS.kv[Dim[2, i]])
                                    elseif cutoff_type == :cut
                                        CH0 = CH[IHf.iCH]
                                        kf = real(CH0.kv[Dim[2, i]])
                                    else
                                        error("Unsupported cutoff_type")
                                    end
                                end
                                w = Dim[3, i] == 1 ? 0. : real(wv[Dim[2, i]])
                                prop+=propagator(kf, kv, w, wv, Ec, Np, CH, IHf, Dim[3, i], lRm, cutoff_type)
                            end
                            temp=prop
                        end
                        Gc[i_f, i_i]=temp
                    else
                        if SYS.cutoff_type == :infty
                            kv, wv = SYS.kv, SYS.wv
                        elseif SYS.cutoff_type == :cut
                            CH0 = CH[IHf.iCH]
                            kv, wv = CH0.kv, CH0.wv
                        end
                        w = Dim[3, i_f] == 1 ? 0. : real(wv[Dim[2, i_f]])
                        Gc[i_f, i_i] = propagator(kf, kv, w, wv, Ec, Np, CH, IHf, Dim[3, i_f], lRm, cutoff_type)
                    end
                    II[i_f, i_i] = 1.0
                end
            end
        end
    end
    # Populate lower triangular part of Vc based on conjugate symmetry

    for i_f in 2:Nt
        #Dimf_IH = IH[Dim[1, i_f]]
        for i_i in 1:(i_f-1)
            #Dimi_IH = IH[Dim[1, i_i]]
            #if Dimf_IH.iCH != Dimi_IH.iCH
            #Vc[i_f, i_i] = conj(Vc[i_i, i_f])
            #else
            Vc[i_f, i_i] = Vc[i_i, i_f]
            #end
        end
    end

    return Vc, Gc, II, IH, Dim
end
#*******************************************************************************************
# RESCATTERING AMPLITUDE  AND POLES 
#*******************************************************************************************
# Calculate rescattering amplitude and  serach poles.
# Calculate the \sum|M|^2 for all channels ->resc0
function M2_channel(T, CH, IH)

    NCH = length(CH)
    resM2 = zeros(Float64, NCH, NCH)
    for iCHf in 1:NCH
        for iCHi in 1:NCH
            for f in CH[iCHf].IHb:CH[iCHf].IHe, i in CH[iCHi].IHb:CH[iCHi].IHe
                #if IH[f].Dimo == 1 && IH[i].Dimo == 1
                resM2[iCHf, iCHi] += abs2(T[IH[f].Dime, IH[i].Dime])
                #end
            end
        end
    end

    return resM2
end
# Show  informations ->res
function showSYSInfo(SYS, Range, qn, IA, CH, IH)

    Nc = eachindex(CH)
    println(repeat('-', 90))
    @printf("%-16s%-15s\n", "channel", "number of exchanges",)

    for i1 in Nc
        @printf("%-15s", String(CH[i1].p[1]) * ":" * String(CH[i1].p[2]))
        for i in Nc
            @printf("%2d ", IA[i1, i].Nex)
        end
        @printf(";  cutoff = %5.3f GeV", CH[i1].cutoff)
        lRm=qn.lRm
        lRm0 = isa(lRm, Int) ? lRm :
               isa(lRm, Tuple{Vararg{Int}}) ? lRm[i1] :
               error("lRm should be Int or Tuple{Vararg{Int}}")
        @printf(";  lRm = %1d\n", lRm0)

    end
    println(repeat('-', 81))
    P = if isdefined(qn, :P) && !isnothing(qn.P)
        qn.P == 1 ? "+" : qn.P == -1 ? "-" : " "
    else
        " "
    end
    C = if isdefined(qn, :C) && !isnothing(qn.C)
        qn.C == 1 ? "+" : qn.C == -1 ? "-" : " "
    else
        " "
    end
    if SYS.potential==:noPW
        println("I(J,P,C)=$(qn.I)/$(qn.Ih)($(qn.J)/$(qn.Jh),$P,$C): independent helicities")
        for ih in eachindex(IH)
            @printf("%-15s: %2d/%1d, %2d/%1d \n", String(CH[IH[ih].iCH].p[1]) * ":" * String(CH[IH[ih].iCH].p[2]), IH[ih].hel[1],
                IH[ih].helh[1], IH[ih].hel[2], IH[ih].helh[2])
        end
    else
        println("I(J,P,C)=$(qn.I)/$(qn.Ih)($(qn.J)/$(qn.Jh),$P,$C)")
    end

    println(repeat('-', 81))
    println("ER=$(Range.ERmax) to $(Range.ERmin) GeV, NER=$(Range.NER)  ;   EI=$(Range.EIt*1e3) MeV, NEI=$(Range.NEI)")
    println(repeat('-', 81))
end
function showPoleInfo(qn, Ec, reslog, filename)
    open(filename, "w") do f
        # 打开文件写入模式会自动清空内容
    end
    Ampmin, Ampminx, Ampminy = 100.0, 100.0, 100.0
    for i in eachindex(Ec)
        Eci = Ec[i]
        logdetVGI = reslog[i]
        open(filename, "a") do file
            write(file, @sprintf("%.8f %.8f %.8f\n", real(Eci), imag(Eci) * 1e3, logdetVGI))
        end
        if Ampmin > logdetVGI
            Ampmin = logdetVGI
            Ampminx = real(Eci)
            Ampminy = imag(Eci) * 1e3
        end
    end


    println(repeat('-', 81))
    P = if isdefined(qn, :P) && !isnothing(qn.P)
        qn.P == 1 ? "+" : qn.P == -1 ? "-" : " "
    else
        " "
    end
    C = if isdefined(qn, :C) && !isnothing(qn.C)
        qn.C == 1 ? "+" : qn.C == -1 ? "-" : " "
    else
        " "
    end
    println("I(J,P,C)=$(qn.I)/$(qn.Ih)($(qn.J)/$(qn.Jh),$P,$C)  pole= $Ampmin at $(Ampminx * 1e3), $Ampminy")
    println(repeat('-', 90))
    return Ampmin, Ampminx, Ampminy
end
# Calculate the rescattering process   ->resc
function resc0(Range, iER, qn, SYS, IA, CH, IH, VVertex)
    # ⚠ 复制 IH 防止并行修改共享引用
    IH_local = deepcopy(IH)

    Ect = ComplexF64[]        # 复数能量
    reslogt = Float64[]       # log|1 - VG|
    Dim = nothing
    TG = nothing
    NCH = length(CH)
    resM2 = zeros(Float64, NCH, NCH)

    # 计算 ER
    #ER = Range.ERmax - (iER - 1) * (Range.ERmax - Range.ERmin) / (Range.NER - 1)
    ER = Range.ERmin + (iER - 1) * (Range.ERmax - Range.ERmin) / (Range.NER - 1)
    # 如果使用 PL 方案，则转换 ER
    if Range.Ep[1] == "L"
        PL = Range.ERmax - iER * (Range.ERmax - Range.ERmin) / (Range.NER - 1)
        PL = Range.ERmin + iER * (Range.ERmax - Range.ERmin) / (Range.NER - 1)
        ER = sqrt((sqrt(PL^2 + p[Range.Ep[2]].m^2) + p[Range.Ep[3]].m)^2 - PL^2)
    end

    # 循环虚部 EI
    NEI = Range.NEI
    for iEI in (-NEI):NEI
        EI = (NEI != 0) ? iEI * Range.EIt / NEI : 0.0
        Ec = ER + EI * im

        # 调用 fVGI 时使用本地 IH_local，避免 race condition
        Vc, Gc, II, IH_local, Dim = fVGI(Ec, qn, SYS, IA, CH, IH_local, VVertex, qn.lRm)
        VGI = II - Vc * Gc
        detVGI = det(VGI)
        logdetVGI = log(abs(detVGI)^2)

        push!(Ect, Ec)
        push!(reslogt, logdetVGI)

        # 仅在 EI=0 时计算 T、TG 和 resM2
        if iEI == 0
            T = inv(VGI) * Vc
            TG = T * Gc
            resM2 = M2_channel(T, CH, IH_local)
        end
    end

    # 如果使用 PL，替换第一个能量
    if Range.Ep[1] == "L"
        Ect[1] = PL
    end

    return Ect, reslogt, resM2, IH_local, Dim, TG
end
# parallel calculation 
function worker_resc(r_range, Range, iER_start, qn, SYS, IA, CH, IH, VVertex, progressbar)
    # r_range 是迭代范围，iER_start 是起始索引（用于回调）

    Ec_local = ComplexF64[]
    ER_local = Float64[]
    reslog_local = Float64[]
    resM2_local = Matrix{Float64}[]  # 应该是 Vector{Matrix{Float64}}
    TGt_local = Matrix{ComplexF64}[]
    IHt_local = Vector{structIndependentHelicity}[]
    Dimt_local = Matrix{Int64}[]

    # 进度条回调函数（仅在工作进程2且需要进度条时有效）
    function progress_callback(pb, idx)
        ProgressBars.update(pb)
    end

    # 根据工作进程ID和progressbar标志决定是否创建进度条
    if myid() == 2 && progressbar
        # 需要知道总迭代次数，这里使用r_range的长度
        pb = ProgressBar(collect(r_range))  # 创建进度条
        callback = i -> progress_callback(pb, i)  # 回调函数
    else
        callback = _ -> nothing
    end

    for (local_idx, iER) in enumerate(r_range)
        res0 = resc0(Range, iER, qn, SYS, IA, CH, deepcopy(IH), VVertex)

        append!(Ec_local, res0[1])
        append!(reslog_local, res0[2])
        push!(resM2_local, res0[3])
        push!(ER_local, real(res0[1][1]))
        push!(IHt_local, res0[4])
        push!(Dimt_local, res0[5])
        push!(TGt_local, res0[6])

        # 回调更新进度条，传入全局索引
        callback(iER_start + local_idx - 1)
    end

    # 返回块起始索引 + 本块结果，确保顺序可控
    return (iER_start, Ec_local, reslog_local, resM2_local,
        ER_local, IHt_local, Dimt_local, TGt_local)
end
function paddingshare(TGt_vec::Vector{Matrix{ComplexF64}})
    # 找出最大维度
    max_dim = maximum(size(m, 1) for m in TGt_vec)
    N_total = length(TGt_vec)
    TGt_padded = zeros(ComplexF64, max_dim, max_dim, N_total)
    # 记录实际矩阵维度
    valid_dims = Vector{Int}(undef, N_total)
    # 多线程填充
    Threads.@threads for i in 1:N_total
        src = TGt_vec[i]
        r, c = size(src)
        valid_dims[i] = r
        copyto!(view(TGt_padded, 1:r, 1:c, i), src)
    end
    # 清理原向量
    TGt_vec = nothing
    TGt_shared = SharedArray(TGt_padded)
    TGt_padded = nothing
    return TGt_shared, valid_dims
end
function dim_to_3d_filled(Dimt::Vector{Matrix{Int}})
    n_vectors = length(Dimt)
    if n_vectors == 0
        return Array{Int}(undef, 3, 0, 0)
    end
    # 找最大 Nt
    max_len = maximum(size(m, 2) for m in Dimt)
    # 分配
    result = zeros(Int, 3, max_len, n_vectors)
    for k in eachindex(Dimt)
        mat = Dimt[k]          # 3 × Nt
        Nt = size(mat, 2)
        result[:, 1:Nt, k] .= mat
    end
    Dim = SharedArray(result)
    return Dim
end
function resc(Sys, qn, Range, channels, Ff, config, VVertex; Np=10, Nx=10, Nphi=5, progressbar=true, output="res/output.txt", showInfo=true)

    # -------------------------
    # 初始化系统
    # -------------------------

    SYS, IA, CH, IH = preprocessing(Sys, qn, channels, Ff, config, Np, Nx, Nphi, showInfo)

    Ec = ComplexF64[]
    ER = Float64[]
    reslog = Float64[]
    resM2 = Matrix{Float64}[]  # Vector{Matrix{Float64}}
    TGt = Matrix{ComplexF64}[]
    IHt = Vector{structIndependentHelicity}[]
    Dimt = Matrix{Int}[]
    if showInfo==true
        showSYSInfo(SYS, Range, qn, IA, CH, IH)
    end

    # -------------------------
    # 分块并行设置
    # -------------------------
    Ntot = Range.NER
    num_workers = nworkers()
    nevt_per_worker = div(Ntot, num_workers)
    # 确保覆盖所有索引
    ranges = []
    start_indices = []
    for i in 0:(num_workers-1)
        start_idx = i * nevt_per_worker + 1
        end_idx = (i == num_workers - 1) ? Ntot : (i + 1) * nevt_per_worker
        push!(ranges, start_idx:end_idx)
        push!(start_indices, start_idx)
    end
    # 2. 在主进程管理进度
    # 使用pmap并行计算
    results = pmap(1:num_workers) do worker_id
        worker_resc(ranges[worker_id], Range, start_indices[worker_id],
            qn, SYS, IA, CH, IH, VVertex,
            progressbar && worker_id == 1 && showInfo==true)  # 只在第一个工作进程显示进度条
    end

    # -------------------------
    # 主进程合并 (按块 start 索引排序)
    # -------------------------
    sort!(results, by=x -> x[1])  # 按块起始 iER 排序
    for block in results
        append!(Ec, block[2])
        append!(reslog, block[3])
        append!(resM2, block[4])
        append!(ER, block[5])
        append!(IHt, block[6])
        append!(Dimt, block[7])
        append!(TGt, block[8])
    end

    # -------------------------
    # 后处理
    # -------------------------
    # 确保输出目录存在
    mkpath("res")

    open("res/" * Sys * ".txt", "w") do f
    end
    if showInfo==true
        showPoleInfo(qn, Ec, reslog, output)
    end

    #填充成array
    TGt = paddingshare(TGt)
    Dimt = dim_to_3d_filled(Dimt)

    return Ec, reslog, resM2, ER, IHt, Dimt, TGt, SYS, IA, CH, IH
end
#------------------------------------------------------------------------------------------
# functions used to calculate the cross section.
#* lambda function 
@inline function lambda(m1, m2, m3)
    m1_sq = m1 * m1
    m2_plus_m3 = m2 + m3
    m2_minus_m3 = m2 - m3
    l = (m1_sq - m2_plus_m3 * m2_plus_m3) * (m1_sq - m2_minus_m3 * m2_minus_m3)
    return l > 0.0 ? sqrt(l) : 0.0
end
#* Calculate cross section for all channels , only for 2-2 process
function simpleXsection(ER, M2, CH, qn; Ep=("cm",))
    Xsection = Matrix{Float64}[]
    NCH = length(CH)
    N = length(ER)
    cons = 0.3894 / (256.0 * pi^3)

    for i in 1:N
        Xs0 = zeros(size(M2[1]))  # Preallocate `Xs0` and overwrite it in each loop iteration instead of reallocating
        W = ER[i]

        for iM2 in 1:NCH
            pi1 = p[CH[iM2].p[1]]
            pi2 = p[CH[iM2].p[2]]
            mi1 = pi1.m
            mi2 = pi2.m
            jitilde = (2.0 * pi1.J + 1.0) * (2.0 * pi2.J + 1.0)
            fac2mi1 = (pi1.Jh == 1) ? 1 : 2.0 * mi1
            fac2mi2 = (pi2.Jh == 1) ? 1 : 2.0 * mi2


            if Ep[1] == "L"
                W = sqrt((sqrt(W^2 + mi1^2) + mi2)^2 - W^2)
            end

            for fM2 in 1:NCH
                pf1 = p[CH[fM2].p[1]]
                pf2 = p[CH[fM2].p[2]]
                mf1 = pf1.m
                mf2 = pf2.m
                fac2mf1 = (pf1.Jh == 1) ? 1 : 2.0 * mf1
                fac2mf2 = (pf2.Jh == 1) ? 1 : 2.0 * mf2

                lam = lambda(W, mf1, mf2) / lambda(W, mi1, mi2) / W^2
                fac2m = fac2mi1 * fac2mi2 * fac2mf1 * fac2mf2
                fac = lam * fac2m * cons * (2.0 * qn.J + 1.0) / jitilde

                Xs0[iM2, fM2] = M2[i][iM2, fM2] * fac
            end
        end

        push!(Xsection, Xs0)
    end

    return Xsection
end
#*******************************************************************************************
# DECAYS
#*******************************************************************************************
#* product the complete informations about the physcial process.
function proc(pf, pin, amps)
    mf = [p[p0].m for p0 in pf]
    namef = [p[p0].nameL for p0 in pf]
    mi = [p[p0].m for p0 in pin]
    namei = [p[p0].nameL for p0 in pin]
    ranges = Tuple([(-p[p0].J):p[p0].Jh:p[p0].J for p0 in pf])
    ch = (pf=pf, namef=namef, mf=mf, pin=pin, namei=namei, mi=mi, amps=amps, ranges=ranges)
end
#------------------------------------------------------------------------------------------
# Get the corresponding IH and Dim for the given case. Note: Interpolation is not performed here simultaneously, as it may cause memory leaks for unknown reasons. -> setTGA
function IHDim(E, Et, Range, TGt, IHt, Dimt)
    ii = Xs.Nsij(E, Range.ERmin, Range.ERmax, Range.NER - 1)
    Elower, Eupper = Et[ii], Et[ii+1]
    dlower, dupper = TGt[2][ii], TGt[2][ii+1]
    if dlower == dupper
        #Tmin, Tmax = TGt[ii+1], TGt[ii]
        #if size(Tmin) == size(Tmax)

        return IHt[ii], Dimt[:, :, ii]
    else
        mid = 0.5 * (Elower + Eupper)
        idx = (E > mid) + 1
        return IHt[ii+idx-1], Dimt[:, :, ii+idx-1]
    end
end
# Frame transition from the static frame of total system  to  cms of two partilce. -> setTGA
function LorentzBoost(k::SVector{5,Float64}, p::SVector{5,Float64})
    kp = k[1] * p[1] + k[2] * p[2] + k[3] * p[3]  # 点积 k ⋅ p
    p5 = sqrt(p[4]^2 - p[1]^2 - p[2]^2 - p[3]^2)
    beta_factor = kp / (p[4] + p5) + k[4]       # β-related factor
    inv_p5 = 1.0 / p5


    k1 = k[1] + p[1] * beta_factor * inv_p5
    k2 = k[2] + p[2] * beta_factor * inv_p5
    k3 = k[3] + p[3] * beta_factor * inv_p5
    k4 = (p[4] * k[4] + kp) * inv_p5
    k5 = k[5]

    return @SVector [k1, k2, k3, k4, k5]
end
function LorentzBoost(momenta::Vector{SVector{5,Float64}}, p::SVector{5,Float64})
    return [LorentzBoost(i, p) for i in momenta]
end
#* set the frame and other things for calculating TGA    The output will flow to -> TGA
function setTGA(para, k::Vector{SVector{5,Float64}}, tecm, i, j)
    kij = k[i] + k[j]
    wij = sqrt(kij * kij)
    IHt, Dimt, TGt, Et, Range = para.IHt, para.Dimt, para.TGt, para.Et, para.Range
    IH, Dim = IHDim(wij, Et, Range, TGt, IHt, Dimt)
    P = @SVector [0.0, 0.0, 0.0, tecm, tecm]
    pLB = @SVector [-kij[1], -kij[2], -kij[3], kij[4], wij]
    kn = LorentzBoost(k, pLB)
    Pn = LorentzBoost(P, pLB)
    ct, st, cp, sp = FR.kph(kn[j])
    theta = acos(ct)
    phi = atan(sp, cp)
    J, Jh = para.qn.J, para.qn.Jh
    D = wignerD(J / Jh, theta, -phi, 0.)
    return (; para..., E=wij, IH=IH, Dim=Dim, k=kn, P=Pn, D=D, resc=(i, j))
end

# auxiliary fuction for TGA to generate the full index for all final particles. ->TGA
function build_full_idx(idx_keep::Vector{Int}, drop::Vector{Int}, drop_vals::Vector{Int}, N::Int)
    full = Vector{Int}(undef, N)

    # 直接使用向量元素，无需拆箱
    d1, d2 = drop
    v1, v2 = drop_vals

    ikeep = 1
    for i in 1:N
        if i == d1
            full[i] = v1
        elseif i == d2
            full[i] = v2
        else
            full[i] = idx_keep[ikeep]
            ikeep += 1
        end
    end

    return full  # 返回 Vector{Int} 而不是 Tuple
end
#* calculate TGA
function TGA(para, cfinal, cinter, ranges)
    ranges = collect(ranges)
    resc = collect(para.resc)

    E, IH, Dim, k, P, Et, TGt, Range, D = para.E, para.IH, para.Dim, copy(para.k), para.P, para.Et, para.TGt, para.Range, para.D
    qn, CH, SYS = para.qn, para.CH, para.SYS


    # Interpolation: placing interpolation here helps prevent memory leaks
    ii = Xs.Nsij(E, Range.ERmin, Range.ERmax, Range.NER - 1)
    Elower, Eupper = Et[ii], Et[ii+1]
    dlower, dupper = TGt[2][ii], TGt[2][ii+1]
    Tlower, Tupper = view(TGt[1], :, :, (ii)), view(TGt[1], :, :, (ii+1))
    TeT = dlower == dupper


    if TeT
        inv_dE = 1.0 / (Eupper - Elower)
        ww = (E - Elower) * inv_dE

    else
        mid = 0.5 * (Elower + Eupper)
        idx = (E > mid) + 1
        TG = view(TGt[1], :, :, (ii+idx-1))
        #TG = TGt[ii+idx-1]

    end

    # Independent helicities for final states
    CHf = CH[cfinal isa String ? SYS.channel[cfinal] : cfinal]
    IHfb, IHfe = CHf.IHb, CHf.IHe
    # Rank of dimensions for intermediate state

    lJJ = qn.J / qn.Jh
    TGAdic = Dict()
    ndx = length(SYS.xv)
    ndphi = length(SYS.pv)
    #loop for all Independent helicities of final state
    keep = filter(i -> !(i in resc), eachindex(ranges))
    left = ntuple(i -> ranges[keep[i]], length(keep))

    for iIHf in IHfb:IHfe
        IHf = IH[iIHf]
        l21 = IHf.hel[2] / IHf.helh[2] - IHf.hel[1] / IHf.helh[1]
        dl21 = Int64(lJJ + l21) + 1
        h1, h2 = IHf.hel[1], IHf.hel[2]
        #loop for dimensions for final state
        for l in Iterators.product(left...)
            l = collect(l)
            TGA = 0.0
            for cinter0 in cinter
                #CHc = CH[SYS.channel[cinter0.ch]]
                ch = cinter0.ch
                CHc = CH[ch isa String ? SYS.channel[ch] : ch]
                m1, m2 = CHc.m[1], CHc.m[2]
                for iIHc in CHc.IHb:CHc.IHe
                    IHc = IH[iIHc]
                    l21c = IHc.hel[2] / IHc.helh[2] - IHc.hel[1] / IHc.helh[1]
                    etap = CHc.P[1] * CHc.P[2] * qn.P * (-1)^(qn.J / qn.Jh - CHc.J[1] / CHc.Jh[1] - CHc.J[2] / CHc.Jh[2])
                    dl21pp = Int64(lJJ + l21c) + 1
                    dl21pm = Int64(lJJ - l21c) + 1
                    la, lb = IHc.hel[1], IHc.hel[2]
                    lp = build_full_idx(l, resc, [la, lb], length(ranges))
                    lm = build_full_idx(l, resc, [-la, -lb], length(ranges))
                    for iDim in IHc.Dimb:IHc.Dime

                        kc = Dim[3, iDim] == 1 ? real(IHc.kon) : real(SYS.kv[Dim[2, iDim]])
                        Eon = sqrt(kc^2 + (m1 > m2 ? m1^2 : m2^2))  # 较重粒子能量
                        E1 = m1 > m2 ? Eon : E - Eon                # 粒子1能量
                        E2 = m1 > m2 ? E - Eon : Eon                # 粒子2能量
                        # loop for integration of angles
                        A = 0.0
                        for j in 1:ndphi
                            #phi
                            cosphi, sinphi = SYS.cp[j], SYS.sp[j]
                            for i in 1:ndx
                                #theta
                                ct = SYS.xv[i]
                                st = sqrt(1.0 - ct^2)
                                #momentum for intermediate state. 
                                px, py, pz = kc * st * cosphi, kc * st * sinphi, kc * ct
                                k[resc[1]] = @SVector[-px, -py, -pz, E1, m1]
                                k[resc[2]] = @SVector[px, py, pz, E2, m2]

                                Ap = cinter0.Vertex(k, P, lp, cinter0.cached)
                                Am = cinter0.Vertex(k, P, lm, cinter0.cached)
                                Dp, Dm = 0., 0.
                                for M in (-qn.J):qn.Jh:qn.J
                                    dM = Int64(lJJ + M / qn.Jh) + 1
                                    expphi = SYS.expphi[dM, j]
                                    Dp += D[dl21, dM] * SYS.d[i][dM, dl21pp] * expphi
                                    Dm += D[dl21, dM] * SYS.d[i][dM, dl21pm] * expphi
                                end
                                A += (Dp * Ap + Dm * Am * etap) * SYS.wxv[i] * SYS.wpv[j]
                            end

                        end

                        if TeT
                            TG0 = Tlower[IHf.Dime, iDim] * (1.0 - ww) + Tupper[IHf.Dime, iDim] * ww #插值
                        else
                            TG0 = TG[IHf.Dime, iDim]
                        end
                        if IHc.hel[1] == 0 && IHc.hel[2] == 0
                            A /= sqrt(2.0)
                        end
                        TGA += 0.5 * (TG0*A) * cinter0.weight  #note that the weights and p20^2/(2pi)^3 is in G0
                    end
                end

            end
            lp = Tuple(build_full_idx(l, resc, [h1, h2], length(ranges)))
            lm = Tuple(build_full_idx(l, resc, [-h1, -h2], length(ranges)))
            TGA *= (2.0 * lJJ + 1.0) / (4.0 * pi)
            TGAdic[lp] = TGA
            # extend from independent helicities to all helicities        
            eta = CHf.P[1] * CHf.P[2] * qn.P * (-1)^(qn.J / qn.Jh - CHf.J[1] / CHf.Jh[1] - CHf.J[2] / CHf.Jh[2])
            TGAdic[lm] = TGA * eta
            if h1 == 0 && h2 == 0
                TGAdic[lp] = TGA * sqrt(2.0)
            end

        end
    end

    return TGAdic
end


#*******************************************************************************************
# CORRELATION FUNCTION IN THE J-HELICITY REPRESENTATION
#*******************************************************************************************
"""
 Convention
 ----------
 qBSE T/TG are stored in the reduced independent-helicity basis:

     Xhat_fi = f_f f_i X_fi,

 with

     f_0 = 1/sqrt(2)   for the true (0,0) helicity state,
     f   = 1           otherwise.

 The free kernel is fundamentally diagonal in J-helicity space:

     F_fi = delta_fi F_i,
     F_ci = delta_ci F_i.

 We first construct Fhat and TGFhat in the same reduced basis as qBSE,
 then remove ONLY the two external factors f_f f_i:

     F_fi   = Fhat_fi   / (f_f f_i),
     TGF_fi = TGFhat_fi / (f_f f_i),
     Psi_fi = F_fi + TGF_fi.

 The probability is then calculated directly from the un-hatted amplitudes:

     Delta_i = sum_f n_f [ |Psi_fi|^2 - |F_fi|^2 ],

 where n_f = 1 for the self-conjugate true (0,0) state and n_f = 2 for a
 nonzero independent representative, accounting for its physical +/- partner.
 The INTERNAL f_c^2 contained in TGhat_fc * Fhat_ci is retained.
"""
const HBARC = 0.1973269804
const CF_PARAM = (Nr=100, r_max=30.0, Nx_kernel=80, eps=0.0im, lRm_CF=1, wminus=1.0/3.0, w0=1.0/3.0, wplus=1.0/3.0)
const INV_SQRT2_CF = 1.0 / sqrt(2.0)
#------------------------------------------------------------------------------------------
# Basic helpers
function energy_from_Range_local(Range, iER)
    ER = Range.ERmax - (iER - 1) * (Range.ERmax - Range.ERmin) / (Range.NER - 1)
    if Range.Ep[1] == "L"
        PL = Range.ERmax - iER * (Range.ERmax - Range.ERmin) / (Range.NER - 1)
        ER = sqrt((sqrt(PL^2 + p[Range.Ep[2]].m^2) + p[Range.Ep[3]].m)^2 - PL^2)
    end
    return ER
end
function trapz_CF(x, y)
    s = zero(eltype(y))
    @inbounds for i in 1:(length(x)-1)
        s += 0.5 * (y[i] + y[i+1]) * (x[i+1] - x[i])
    end
    return s
end
@inline gaussian_source_CF(r, R) = exp(-r^2 / (4R^2)) / ((4pi)^(3/2) * R^3)
@inline helicity_value_CF(IH0) = IH0.hel[2] / IH0.helh[2] - IH0.hel[1] / IH0.helh[1]
@inline d_index_CF(J, lambda) = Int(round(J + lambda)) + 1
@inline true_zero_CF(IH0) = IH0.hel[1] == 0 && IH0.hel[2] == 0
@inline fixed_parity_f_CF(IH0) = true_zero_CF(IH0) ? INV_SQRT2_CF : 1.0
@inline physical_helicity_multiplicity_CF(IH0) = true_zero_CF(IH0) ? 1.0 : 2.0
function eta_parity_CF(qn, CH0)
    J = qn.J / qn.Jh
    s1 = CH0.J[1] / CH0.Jh[1]
    s2 = CH0.J[2] / CH0.Jh[2]
    return qn.P * CH0.P[1] * CH0.P[2] * (-1)^Int(round(J - s1 - s2))
end
#------------------------------------------------------------------------------------------
# Endpoint factor for the reduced free matrix
"""
 Fhat_xi = f_x f_i delta_xi F_i.

 For true (0,0), the state exists only for the allowed parity.  No extra
 (1+etaP) is inserted here: after dividing by f_x f_i we recover exactly
 F_xi = delta_xi F_i, including F_00 = F_0.
"""
@inline function free_parity_endpoint_factor_CF(IHx, IHi, etaP)
    fx = fixed_parity_f_CF(IHx)
    fi = fixed_parity_f_CF(IHi)
    if true_zero_CF(IHx) && true_zero_CF(IHi)
        return etaP == 1 ? fx * fi : 0.0
    end
    return fx * fi
end
@inline raw_external_factor_CF(IHf, IHi) = fixed_parity_f_CF(IHf) * fixed_parity_f_CF(IHi)
@inline raw_from_reduced_CF(Ahat, IHf, IHi) = Ahat / raw_external_factor_CF(IHf, IHi)
#------------------------------------------------------------------------------------------
# Helicity selection
function selected_helicities_CF(IH, channel, lambdas)
    out = Int[]
    for ih in eachindex(IH)
        IH[ih].iCH == channel || continue
        lambda = helicity_value_CF(IH[ih])
        if lambdas === nothing || any(abs(lambda - lambda0) < 1e-10 for lambda0 in lambdas)
            push!(out, ih)
        end
    end
    return out
end
#------------------------------------------------------------------------------------------
# Momentum belonging to one qBSE dimension
@inline function momentum_from_dim_CF(idim, Dim, IH, SYS, CH)
    ih = Dim[1, idim]
    Dim[3, idim] == 1 && return real(IH[ih].kon)
    iq = Dim[2, idim]
    SYS.cutoff_type == :infty && return real(SYS.kv[iq])
    SYS.cutoff_type == :cut && return real(CH[IH[ih].iCH].kv[iq])
    error("Unsupported cutoff_type: $(SYS.cutoff_type)")
end
#------------------------------------------------------------------------------------------
# Raw single-branch radial kernel
# F_i^J(k,r) = 1/2 int_{-1}^{1} dx d^J_{0,lambda_i}(theta) exp(i k r x).
function precompute_radial_kernel_CF(lambda_vals, J)
    xs, ws = gausslegendre(CF_PARAM.Nx_kernel)
    iM0 = d_index_CF(J, 0.0)
    coeff = Array{ComplexF64}(undef, length(lambda_vals), length(xs))
    @inbounds for ix in eachindex(xs)
        d = wignerd(J, acos(clamp(xs[ix], -1.0, 1.0)))
        for i in eachindex(lambda_vals)
            coeff[i, ix] = ws[ix] * d[iM0, d_index_CF(J, lambda_vals[i])]
        end
    end
    return xs, coeff
end
@inline function free_radial_kernel_CF(z, xs, coeff, i)
    s = 0.0 + 0.0im
    @inbounds @simd for ix in eachindex(xs)
        s += coeff[i, ix] * cis(z * xs[ix])
    end
    return 0.5 * s
end
#------------------------------------------------------------------------------------------
# Remove the numerical q ~= k discretization artifact
function interpolate_CF_artifact(k, C, q_grid; k_artifact_min::Real=0.1, width::Real=0.015)
    Cnew = copy(C)
    for qv in q_grid
        qv < k_artifact_min && continue
        bad = findall(abs.(k .- qv) .<= width)
        isempty(bad) && continue
        il = first(bad) - 1
        ir = last(bad) + 1
        (il <= 1 || ir >= length(k)) && continue
        kL, kR = k[il], k[ir]
        CL, CR = C[il], C[ir]
        sL = (C[il] - C[il-1]) / (k[il] - k[il-1])
        sR = (C[ir+1] - C[ir]) / (k[ir+1] - k[ir])
        h = kR - kL
        for ik in bad
            t = (k[ik] - kL) / h
            h00 = 2t^3 - 3t^2 + 1
            h10 = t^3 - 2t^2 + t
            h01 = -2t^3 + 3t^2
            h11 = t^3 - t^2
            Cnew[ik] = h00 * CL + h10 * h * sL + h01 * CR + h11 * h * sR
        end
    end
    return Cnew
end
@inline function phase_shift_from_T_CF(Ton, kon, ER)
    abs(Ton) < 1e-14 && return 0.0
    return atan(imag(Ton), real(Ton))
end
#------------------------------------------------------------------------------------------
# Prepare CF
function prepare_correlation_function_J(Range, qn, SYS, IA, CH, IH, VVertex; channel::Int=1, J::Real=qn.J/qn.Jh, lambdas=nothing, progressbar::Bool=true)
    P = CF_PARAM
    tol = 1e-10
    r_grid = collect(range(0.0, P.r_max / HBARC, length=P.Nr))
    CHc = CH[channel]
    m1, m2 = CHc.m
    threshold = m1 + m2
    etaP = eta_parity_CF(qn, CHc)

    ih_base = selected_helicities_CF(IH, channel, lambdas)
    isempty(ih_base) && error("No selected helicity for channel $channel")
    lambda_vals = [helicity_value_CF(IH[h]) for h in ih_base]
    nH = length(ih_base)

    i0 = findfirst(lambda -> abs(lambda) < tol, lambda_vals)
    i1 = findfirst(lambda -> abs(abs(lambda) - 1.0) < tol, lambda_vals)
    i0 === nothing && error("No lambda=0 independent helicity was found. lambda_vals=$lambda_vals")
    i1 === nothing && error("No |lambda|=1 independent helicity was found. lambda_vals=$lambda_vals")

    xs, coeff = precompute_radial_kernel_CF(lambda_vals, J)
    ER_CF = sort!(unique!(vcat(threshold, filter(E -> E > threshold, [energy_from_Range_local(Range, iER) for iER in 1:Range.NER]))))
    q_grid = SYS.cutoff_type == :infty ? collect(real.(SYS.kv)) : SYS.cutoff_type == :cut ? collect(real.(CHc.kv)) : error("Unsupported cutoff_type: $(SYS.cutoff_type)")

    kon_vals = Float64[]
    delta0_table = Vector{Vector{Float64}}()
    delta1_table = Vector{Vector{Float64}}()
    Ton_abs = Float64[]
    Ton_re = Float64[]
    Ton_im = Float64[]
    ER_vals = Float64[]
    Ton0_vals = ComplexF64[]
    Ton1_vals = ComplexF64[]
    phase0_deg = Float64[]
    phase1_deg = Float64[]

    # =========================================================
    # CF calculation progress bar
    # =========================================================
    ER_iterator = progressbar ? ProgressBar(ER_CF) : ER_CF

    for ER in ER_iterator
        k2 = ((ER^2 - (m1 + m2)^2) * (ER^2 - (m1 - m2)^2)) / (4ER^2)
        k2 >= -100eps(Float64) || continue
        kon = sqrt(max(k2, 0.0))

        Vc, Gc, II, IHn, Dim = fVGI(ComplexF64(ER) + P.eps, qn, SYS, IA, CH, deepcopy(IH), VVertex, P.lRm_CF)
        T = inv(II - Vc * Gc) * Vc
        TG = T * Gc

        ih = selected_helicities_CF(IHn, channel, lambdas)
        length(ih) == nH || error("Helicity number changed at E=$ER")
        for i in 1:nH
            abs(helicity_value_CF(IHn[ih[i]]) - lambda_vals[i]) < tol || error("Helicity ordering changed at i=$i")
        end

        d0 = IHn[ih[i0]].Dime
        d1 = IHn[ih[i1]].Dime
        Ton0 = Dim[3, d0] == 1 ? T[d0, d0] : ComplexF64(NaN, NaN)
        Ton1 = Dim[3, d1] == 1 ? T[d1, d1] : ComplexF64(NaN, NaN)
        push!(ER_vals, ER)
        push!(Ton0_vals, Ton0)
        push!(Ton1_vals, Ton1)
        push!(phase0_deg, isfinite(real(Ton0)) ? phase_shift_from_T_CF(Ton0, kon, ER) * 180 / pi : NaN)
        push!(phase1_deg, isfinite(real(Ton1)) ? phase_shift_from_T_CF(Ton1, kon, ER) * 180 / pi : NaN)

        dim_list = Int[]
        ihloc = Int[]
        q_list = Float64[]
        for c in 1:nH, d in IHn[ih[c]].Dimb:IHn[ih[c]].Dime
            Dim[1, d] == ih[c] || error("Dimension/helicity mismatch")
            push!(dim_list, d)
            push!(ihloc, c)
            push!(q_list, momentum_from_dim_CF(d, Dim, IHn, SYS, CH))
        end
        nDim = length(dim_list)

        function delta_for_initial(i)
            Delta = zeros(Float64, P.Nr)
            Fci_hat = Vector{ComplexF64}(undef, nDim)
            IHi = IHn[ih[i]]
            fi = fixed_parity_f_CF(IHi)

            @inbounds for ir in eachindex(r_grid)
                r = r_grid[ir]
                for jd in 1:nDim
                    c = ihloc[jd]
                    if c == i
                        IHc = IHn[ih[c]]
                        rawFi = free_radial_kernel_CF(q_list[jd] * r, xs, coeff, i)
                        Fci_hat[jd] = free_parity_endpoint_factor_CF(IHc, IHi, etaP) * rawFi
                    else
                        Fci_hat[jd] = 0.0 + 0.0im
                    end
                end

                rawFi_on = free_radial_kernel_CF(kon * r, xs, coeff, i)
                for f in 1:nH
                    IHf = IHn[ih[f]]
                    ff = fixed_parity_f_CF(IHf)
                    dim_f = IHf.Dime
                    Dim[3, dim_f] == 1 || continue

                    Ffi_hat = f == i ? free_parity_endpoint_factor_CF(IHf, IHi, etaP) * rawFi_on : 0.0 + 0.0im
                    TGF_hat = 0.0 + 0.0im
                    for jd in 1:nDim
                        TGF_hat += TG[dim_f, dim_list[jd]] * Fci_hat[jd]
                    end

                    fffi = ff * fi
                    Ffi = Ffi_hat / fffi
                    TGF = TGF_hat / fffi
                    Psi = Ffi + TGF
                    final_mult = physical_helicity_multiplicity_CF(IHf)
                    Delta[ir] += final_mult * (abs2(Psi) - abs2(Ffi))
                end
            end
            return Delta
        end

        Delta0 = delta_for_initial(i0)
        Delta1 = delta_for_initial(i1)
        push!(kon_vals, kon)
        push!(delta0_table, Delta0)
        push!(delta1_table, Delta1)
        Ton_store = isfinite(real(Ton1)) ? Ton1 : isfinite(real(Ton0)) ? Ton0 : (0.0 + 0.0im)
        push!(Ton_abs, abs(Ton_store))
        push!(Ton_re, real(Ton_store))
        push!(Ton_im, imag(Ton_store))
    end

    return (
        r_grid=r_grid, kon_vals=kon_vals,
        delta0_table=delta0_table, delta1_table=delta1_table,
        delta_m1_table=delta1_table, delta_p1_table=delta1_table,
        Ton_abs=Ton_abs, Ton_re=Ton_re, Ton_im=Ton_im,
        ER_vals=ER_vals, Ton0_vals=Ton0_vals, Ton1_vals=Ton1_vals,
        phase0_deg=phase0_deg, phase1_deg=phase1_deg,
        J=J, channel=channel, q_grid=q_grid, etaP=etaP, lambda_vals=lambda_vals,
        i0=i0, i1=i1, lRm_CF=P.lRm_CF, Nx_kernel=P.Nx_kernel,
        wminus=Float64(P.wminus), w0=Float64(P.w0), wplus=Float64(P.wplus),
    )
end
#------------------------------------------------------------------------------------------
# Scattering-wave asymptotic check in the un-hatted J^P convention
function check_CF_scattering_asymptotic(Range, qn, SYS, IA, CH, IH, VVertex; channel::Int=1, J::Real=qn.J/qn.Jh, lambdas=nothing, k_test::Real=0.10, r_min::Real=5.0, r_max::Real=100.0, Nr::Int=600, tail_fraction::Real=0.25)
    k_test > 0 || error("k_test must be > 0.")
    r_max > r_min || error("r_max must be larger than r_min.")
    Nr >= 20 || error("Nr must be >= 20.")

    CHc = CH[channel]
    m1, m2 = CHc.m
    ER = sqrt(m1^2 + k_test^2) + sqrt(m2^2 + k_test^2)
    etaP = eta_parity_CF(qn, CHc)
    ih_base = selected_helicities_CF(IH, channel, lambdas)
    isempty(ih_base) && error("No selected helicities for channel $channel.")
    lambda_vals = [helicity_value_CF(IH[h]) for h in ih_base]
    nH = length(ih_base)
    xs, coeff = precompute_radial_kernel_CF(lambda_vals, J)

    Vc, Gc, II, IHn, Dim = fVGI(ComplexF64(ER) + CF_PARAM.eps, qn, SYS, IA, CH, deepcopy(IH), VVertex, CF_PARAM.lRm_CF)
    T = inv(II - Vc * Gc) * Vc
    TG = T * Gc
    ih = selected_helicities_CF(IHn, channel, lambdas)
    length(ih) == nH || error("Helicity number changed in asymptotic check.")

    dim_list = Int[]
    ihloc = Int[]
    q_list = Float64[]
    for c in 1:nH, d in IHn[ih[c]].Dimb:IHn[ih[c]].Dime
        Dim[1, d] == ih[c] || error("Dimension/helicity mismatch.")
        push!(dim_list, d)
        push!(ihloc, c)
        push!(q_list, momentum_from_dim_CF(d, Dim, IHn, SYS, CH))
    end
    nDim = length(dim_list)

    r_fm = collect(range(r_min, r_max, length=Nr))
    r_nat = r_fm ./ HBARC
    results = NamedTuple[]

    println()
    println("============================================================")
    println("        CF SCATTERING-WAVE ASYMPTOTIC CHECK")
    println("============================================================")
    @printf("k_test = %.8f GeV,  E_test = %.8f GeV\n", k_test, ER)
    println("Diagnostic norm: sqrt(sum_f n_f |TGF_fi|^2), using un-hatted J^P amplitudes")
    println("------------------------------------------------------------")

    for i in 1:nH
        IHi = IHn[ih[i]]
        fi = fixed_parity_f_CF(IHi)
        A = zeros(Float64, Nr)
        Sfi = zeros(ComplexF64, nH, Nr)
        for ir in 1:Nr
            r = r_nat[ir]
            Fci_hat = zeros(ComplexF64, nDim)
            for jd in 1:nDim
                c = ihloc[jd]
                c == i || continue
                IHc = IHn[ih[c]]
                rawFi = free_radial_kernel_CF(q_list[jd] * r, xs, coeff, i)
                Fci_hat[jd] = free_parity_endpoint_factor_CF(IHc, IHi, etaP) * rawFi
            end

            norm2 = 0.0
            for f in 1:nH
                IHf = IHn[ih[f]]
                ff = fixed_parity_f_CF(IHf)
                dim_f = IHf.Dime
                Dim[3, dim_f] == 1 || continue
                TGF_hat = 0.0 + 0.0im
                for jd in 1:nDim
                    TGF_hat += TG[dim_f, dim_list[jd]] * Fci_hat[jd]
                end
                TGF = TGF_hat / (ff * fi)
                Sfi[f, ir] = TGF
                norm2 += physical_helicity_multiplicity_CF(IHf) * abs2(TGF)
            end
            A[ir] = sqrt(norm2)
        end

        rA = r_fm .* A
        itail = max(2, Int(floor((1.0 - tail_fraction) * Nr)) + 1)
        tail_inds = itail:Nr
        imid1 = max(1, Int(floor((1.0 - 2tail_fraction) * Nr)) + 1)
        mid_inds = imid1:(itail-1)
        mid_rms = sqrt(sum(abs2, A[mid_inds]) / length(mid_inds))
        tail_rms = sqrt(sum(abs2, A[tail_inds]) / length(tail_inds))
        decay_ratio = mid_rms > 0 ? tail_rms / mid_rms : NaN
        @printf("lambda_i = %+6.2f   tail/mid = %.6e\n", lambda_vals[i], decay_ratio)
        push!(results, (i=i, lambda=lambda_vals[i], r_fm=copy(r_fm), A=A, rA=rA, Sfi=Sfi, mid_rms=mid_rms, tail_rms=tail_rms, decay_ratio=decay_ratio))
    end

    println("============================================================")
    println()
    return (k_test=Float64(k_test), ER_test=Float64(real(ER)), J=Float64(J), etaP=etaP, r_fm=r_fm, lambda_vals=lambda_vals, results=results)
end
#------------------------------------------------------------------------------------------
# Correlation function
function correlation_function_J(cache; R_source::Real=1.0, remove_grid_artifact::Bool=true, k_artifact_min::Real=0.05, artifact_width::Real=0.015)
    r = cache.r_grid
    S = gaussian_source_CF.(r, R_source / HBARC)
    normS = 4pi * trapz_CF(r, r .^ 2 .* S)
    abs(normS - 1.0) > 1e-3 && @warn("Gaussian source is not sufficiently covered: R=$R_source fm, integrated norm=$normS. Increase r_max.")
    weight = r .^ 2 .* S
    prefactor = 4pi * (2cache.J + 1)
    C = Vector{Float64}(undef, length(cache.kon_vals))
    w1 = cache.wminus + cache.wplus
    @inbounds for ie in eachindex(C)
        Delta = cache.w0 .* cache.delta0_table[ie] .+ w1 .* cache.delta1_table[ie]
        C[ie] = 1 + prefactor * trapz_CF(r, weight .* Delta)
    end
    if remove_grid_artifact
        C = interpolate_CF_artifact(cache.kon_vals, C, cache.q_grid; k_artifact_min=k_artifact_min, width=artifact_width)
    end
    return (cache.kon_vals, C, cache.Ton_abs, cache.Ton_re, cache.Ton_im)
end


end
