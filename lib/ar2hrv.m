function mt = ar2hrv(mt_a)
% AR2HRV Converts seismic moment tensor from Aki and Richards to Harvard (GCMT).
% From [Mxx, Myy, Mzz, Mxy, Mxz, Myz] to [Mrr, Mtt, Mpp, Mrt, Mrp, Mtp].
%
% Author: Miroslav HALLO
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% mt_a - 1x6 vector of seismic moment tensor in Aki and Richards notation
%
% OUTPUT:
% mt - 1x6 vector of seismic moment tensor in Harvard (GCMT) notation
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input validation
if ~isvector(mt_a) || numel(mt_a) ~= 6
    error('ar2hrv:InvalidSize', ...
          'Expected vector of 6 components, got size [%s].', num2str(size(mt_a)));
end

% Reorder: [Mzz, Mxx, Myy, Mxz, Myz, Mxy]
mt = mt_a([3, 1, 2, 5, 6, 4]);

% Flip signs for Mrp (-Myz) and Mtp (-Mxy)
mt([5, 6]) = -mt([5, 6]);

end
