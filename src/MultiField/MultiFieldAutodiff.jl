function CellData.SkeletonCellFieldPair(
  cf_plus::Union{MultiFieldFEFunction,MultiFieldCellField},
  cf_minus::Union{MultiFieldFEFunction,MultiFieldCellField}
)
  cfs = map(SkeletonCellFieldPair,cf_plus,cf_minus)
  MultiFieldCellField(cfs)
end

#################################
## Split and monolithic multifield autodiff
# - split: compute the gradient for each field separately
# - monolithic: compute the gradient for all fields together (original)
#
# For most problems, the split version is faster because the ForwardDiff
# chunk size is smaller. In addition, the split version allows for fields to
# ve defined on different triangulations.
#
# TODO: Currently, this is only implemented for the gradient and jacobian.
#  The Hessian is proplematic because the off-diagonal blocks are missed.

UNKNOWN_AD_TYPE(ad_type) = """Unknown ad_type = $ad_type
  Options:
  - :split      -- compute the gradient for each field separately, then merge
  - :monolithic -- compute the gradient for all fields together
"""

for (op,_op) in ((:gradient,:_gradient),(:jacobian,:_jacobian))
  @eval begin
    function FESpaces.$(op)(f::Function,uh::MultiFieldFEFunction;ad_type=:split,kwargs...)
      fuh = f(uh)
      if ad_type == :split
        multifield_autodiff_split($op,f,uh,fuh;kwargs...)
      elseif ad_type == :monolithic
        FESpaces.$(_op)(f,uh,fuh;kwargs...)
      else
        @notimplemented UNKNOWN_AD_TYPE(ad_type)
      end
    end
  end
end

# Defaults to monolithic for the Hessian
function FESpaces.hessian(f::Function,uh::MultiFieldFEFunction;ad_type=:monolithic,kwargs...)
  fuh = f(uh)
  if ad_type == :split
    @notimplemented "Hessian AD with ad_type = :split is not currently implemented. Use ad_type = :monolithic instead."
  elseif ad_type == :monolithic
    FESpaces._hessian(f,uh,fuh;kwargs...)
  else
    @notimplemented UNKNOWN_AD_TYPE(ad_type)
  end
end

for (op,_op,fd_op) in ((:gradient,:_gradient,:(ForwardDiff.gradient)),(:jacobian,:_jacobian,:(ForwardDiff.jacobian)))
  @eval begin

    # On each domain, we only differentiate w.r.t. the fields that can be evaluated there.
    # The others cannot appear in the integrand, so their blocks vanish.
    function multifield_autodiff_split(::typeof($op),f,uh,fuh;tag::GridapADTag=get_ad_level(fuh)+1)
      contribs = DomainContribution(;ad_level = tag)
      nfields = num_fields(uh)
      for trian in get_domains(fuh)
        fuh_t = DomainContribution(trian,get_contribution(fuh,trian))
        fields = filter(k -> is_change_possible(get_triangulation(uh[k]),trian),1:nfields)
        isempty(fields) && continue
        terms = map(fields) do k
          f_k = uk -> f((uh[1:k-1]...,uk,uh[k+1:end]...))
          get_contribution(FESpaces.$(_op)(f_k,uh[k],fuh_t;tag),trian)
        end
        add_contribution!(contribs,trian,Arrays.autodiff_combine_contributions($fd_op,terms,fields,nfields))
      end
      return contribs
    end

  end
end
