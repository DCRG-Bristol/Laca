function q = horseshoe(coords,p,gamma,core)
%HORSESHOE calculates the induced velocity at point p from a horseshoe
%vortex specified by coords with strength gamma
%   coords is a (3,4) matrix which are the N verticies of the ring in a
%   clockwise order (start from LE inboard,e.g LE->LE->TE->TE)
%   core (optional) is the wake-leg core size as a fraction of the horseshoe
%   width |coords(:,2)-coords(:,1)|; default laca.vlm.core_ratio(). The legs
%   use core radius rc = core*width (see semiinfinite_vortex_line).
if nargin < 4
    core = laca.vlm.core_ratio();
end
w = coords(:,2) - coords(:,1);
rc = core*sqrt(w(1)*w(1) + w(2)*w(2) + w(3)*w(3));
q = laca.vlm.vortex_line(coords(:,1),coords(:,2),p,gamma);
q = q + laca.vlm.semiinfinite_vortex_line(coords(:,1),coords(:,4),p,-gamma,1e-6,rc);
q = q + laca.vlm.semiinfinite_vortex_line(coords(:,2),coords(:,3),p,gamma,1e-6,rc);
end
