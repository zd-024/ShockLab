classdef isentropic
%ISENTROPIC  Perfect-gas isentropic flow relations (one-dimensional, steady).
%   Stagnation ratios, the area-Mach relation and its inverse, and the thrust coefficient.
    methods (Static)
        function r = T0_T(M, g),  r = 1 + (g-1)/2*M.^2;  end
        function r = p0_p(M, g),  r = (1 + (g-1)/2*M.^2).^(g/(g-1));  end
        function r = rho0_rho(M, g), r = (1 + (g-1)/2*M.^2).^(1/(g-1)); end
        function r = A_Astar(M, g)
            r = (1./M) .* ((2/(g+1)) * (1 + (g-1)/2*M.^2)).^((g+1)/(2*(g-1)));
        end
        function M = M_from_pressure_ratio(p0_over_p, g)
            M = sqrt(2/(g-1) * (p0_over_p.^((g-1)/g) - 1));
        end
        function M = M_from_area(Ar, g, branch)
            %M_FROM_AREA  Mach number for A/A* = Ar; branch 'supersonic' (default) or 'subsonic'. Bisection (robust).
            if nargin < 3, branch = 'supersonic'; end
            if strcmp(branch, 'supersonic'), lo = 1; hi = 60; else, lo = 1e-4; hi = 1; end
            f = @(M) jet.isentropic.A_Astar(M, g) - Ar;
            for k = 1:200
                mid = 0.5*(lo+hi);
                if (f(mid) > 0) == strcmp(branch, 'supersonic'), hi = mid; else, lo = mid; end
            end
            M = 0.5*(lo+hi);
        end
        function CF = thrust_coefficient(eps, pe_p0, pa_p0, g)
            %THRUST_COEFFICIENT  Ideal CF = F/(p0 At) for expansion ratio eps, exit pressure ratio pe/p0 and ambient pa/p0.
            CF = sqrt(2*g^2/(g-1) * (2/(g+1))^((g+1)/(g-1)) * (1 - pe_p0.^((g-1)/g))) + (pe_p0 - pa_p0).*eps;
        end
    end
end
