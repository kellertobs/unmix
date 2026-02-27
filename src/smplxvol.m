% smplxvol:  unmix subroutine to calculate proxy simplex volume 
%
%   [f] = smplxvol(F)
%
%   The routine calculates the volume of a (p-1)-dimensional 
%   simplex used in the objective function of the optimisation for
%   identifying external mixing end-members. The simplex volume is
%   calculated as
%
%   V = abs(det(Fa))
%
%   for the square augmented end-member matrix Fa = [F,ones(p,1)] in RCP space.
%
%   F      : input end-member compositions in RCP space
%
%   V      : output volume for (p-1)-dimensional simplex
%
% created  : 2020-05-05  Tobias Keller, University of Glasgow
% modified : 2026-02-25     "
% license  : GNU General Public License v3.0


function V = smplxvol(F)

p  = size(F,1);
Fa = [F,ones(p,1)];
V  = abs(det(Fa))/factorial(p-1);

end  % end function
