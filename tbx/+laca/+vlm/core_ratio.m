function k = core_ratio()
%CORE_RATIO Default vortex core size for trailing wake legs, as a fraction of
%   the width of the horseshoe they belong to (|bound vortex segment|).
%   horseshoe uses core radius rc = k*width, and semiinfinite_vortex_line
%   regularises the distance as d^2 -> d^2 + rc^2, so the induced velocity of a
%   wake leg stays finite instead of diverging as 1/d. Bound segments are not
%   regularised (their control points sit only ~1/4 panel chord away).
%   Pass an explicit ratio as horseshoe's 4th argument to override; 0 gives
%   the classic singular behaviour. Compile-time default: re-run
%   laca.vlm.gen_VLM_C after changing it.
k = 0.15;
end
