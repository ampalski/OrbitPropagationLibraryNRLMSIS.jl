mutable struct GTS3C{T<:Real}
    TLB::T
    S::T
    DB04::T
    DB16::T
    DB28::T
    DB32::T
    DB40::T
    DB48::T
    DB01::T
    ZA::T
    T0::T
    Z0::T
    G0::T
    RL::T
    DD::T
    DB14::T
    TR12::T
end

mutable struct MESO7{T<:Real}
    TN1::MVector{5, T}
    TN2::MVector{4, T}
    TN3::MVector{5, T}
    TGN1::MVector{2, T}
    TGN2::MVector{2, T}
    TGN3::MVector{2, T}
end

mutable struct DMIX{T<:Real}
    DM04::T
    DM16::T
    DM28::T
    DM32::T
    DM40::T
    DM01::T
    DM14::T
end

mutable struct LPOLY{T<:Real}
    PLG::MMatrix{9, 4, T, 36}
    CTLOC::T
    STLOC::T
    C2TLOC::T
    S2TLOC::T
    C3TLOC::T
    S3TLOC::T
    CLONG::T
    SLONG::T
    DAY::T
    DF::T
    DFA::T
    APD::T
    APDF::T
    APT::MVector{4, T}
    XLONG::T
end

mutable struct PARMB{T<:Real}
    GSURF::T
    RE::T
end
