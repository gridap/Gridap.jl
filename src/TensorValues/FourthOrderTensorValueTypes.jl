"""
    FourthOrderTensorValue{D1,D2,D3,D4,T,L} = HighOrderTensorValue{Tuple{D1,D2,D3,D4},T,4,L}

Alias representing a fourth-order `D1`×`D2`×`D3`×`D4` tensor. It must hold
`L` = `D1`\\*`D2`\\*`D3`\\*`D4`.

If no dimension parameter or only `D1` is given to the constructor, `D1`=`D2`=`D3`=`D4` is assumed.
The remaining constructors are those of [`HighOrderTensorValue`](@ref).
"""
const FourthOrderTensorValue{D1,D2,D3,D4,T,L} = HighOrderTensorValue{Tuple{D1,D2,D3,D4},T,4,L}

FourthOrderTensorValue(args...) = HighOrderTensorValue(Val(4), args...)
FourthOrderTensorValue{D}(args...) where D = HighOrderTensorValue{Tuple{D,D,D,D}}(args...)
FourthOrderTensorValue{D1,D2,D3,D4}(args...) where {D1,D2,D3,D4} = HighOrderTensorValue{Tuple{D1,D2,D3,D4}}(args...)
