function mt_a = hrv2ar(mt)
% HRV2AR Converts seismic moment tensor from Harvard (GCMT) to Aki and Richards.
% From [Mrr, Mtt, Mpp, Mrt, Mrp, Mtp] to [Mxx, Myy, Mzz, Mxy, Mxz, Myz].
%
% Author: Miroslav HALLO
% Copyright (C) 2026 Miroslav Hallo
% This program is published under the GNU General Public License (GNU GPL).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% mt - 1x6 vector of seismic moment tensor in Harvard (GCMT) notation
%
% OUTPUT:
% mt_a - 1x6 vector of seismic moment tensor in Aki and Richards notation
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Input validation
if ~isvector(mt) || numel(mt) ~= 6
    error('hrv2ar:InvalidSize', ...
          'Expected vector of 6 components, got size [%s].', num2str(size(mt)));
end

% Reorder: [Mtt, Mpp, Mrr, Mtp, Mrt, Mrp]
mt_a = mt([2, 3, 1, 6, 4, 5]);

% Flip signs for Mxy (-Mtp) and Myz (-Mrp)
mt_a([4, 6]) = -mt_a([4, 6]);

end
