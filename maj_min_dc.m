% MAJ_MIN_DC Decomposition of non-DC MT into Major and Minor DC MTs.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Decompose seismic non-DC MT into Major and Minor DC MTs with preserved
% dominant eigenvector (P- or T-axis).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Author: Miroslav HALLO
% Charles University in Prague, Faculty of Mathematics and Physics
% E-mail: hallo@karel.troja.mff.cuni.cz
% Revision 2017/02: The first version of the function
% Revision 2018/12: Enhanced version
% Revision 2026/04: New Matlab version
% Tested in Matlab R2025b
% Method:
% Hallo, M., Asano, K., Gallovic, F. (2017): Bayesian inference and
%      interpretation of centroid moment tensors of the 2016 Kumamoto
%      earthquake sequence, Kyushu, Japan, Earth, Planets and Space, 69:134.
%      https://doi.org/10.1186/s40623-017-0721-4
% Hallo, M., Oprsal, I., Asano, K., Gallovic, F. (2019): Seismotectonics of
%      the 2018 Northern Osaka M6.1 earthquake and its aftershocks: joint
%      movements on strike-slip and reverse faults in inland Japan, Earth,
%      Planets and Space, 71:34. https://doi.org/10.1186/s40623-019-1016-8
%
% Copyright (C) 2017,2018,2026 Miroslav Hallo
%
% This program is published under the GNU General Public License (GNU GPL).
%
% This program is free software: you can modify it and/or redistribute it
% or any derivative version under the terms of the GNU General Public
% License as published by the Free Software Foundation, either version 3
% of the License, or (at your option) any later version.
%
% This code is distributed in the hope that it will be useful, but WITHOUT
% ANY WARRANTY. We would like to kindly ask you to acknowledge the authors
% and don't remove their names from the code.
%
% You should have received a copy of the GNU General Public License along
% with this program. If not, see <http://www.gnu.org/licenses/>.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% INIT:
close all;
clearvars;
projRoot = fileparts(which(mfilename));
addpath(fullfile(projRoot, 'lib'));
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:

% ASCII text file with Moment Tensors in Harvard notation (GCMT format)
% [Mrr, Mtt, Mpp, Mrt, Mrp, Mtp, Text]
% Note: Input components can be in normalized units (arbitrary scale).
% The decomposition preserves relative ratios, not absolute seismic moments.
mt_file = 'example_mt.txt';

% Dots per inch for output figures
DPI = 300;

% Size of font for output figure titles
FONT_SZ = 12;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Constants
real_M0_exp = 5;  % Minimum exponent for real M0 units (10^real_M0_exp)

% Create directory for results
resDir = fullfile(projRoot, 'results_matlab');
if ~exist(resDir, 'dir')
    mkdir(resDir);
end

% Prepare timestamp
timestamp = datetime('now', 'Format', 'yyyyMMdd_HHmmss');

% Read file with Moment Tensors
fid = fopen(mt_file,'r');
if fid == -1
    disp('ERROR: Input file not found!');
    return
end
mtlist = textscan(fid,'%f %f %f %f %f %f %[^\n]', 'CommentStyle', '#');
fclose(fid);

total = length(mtlist{1,1});
num_digits = max(numel(num2str(total)), 2);
if total == 0
    disp('ERROR: No moment tensors in the input file!')
    return
end

% Prepare for outputs
outcount = 0;
major_sdr1_all = zeros(total, 3);
major_sdr2_all = zeros(total, 3);
minor_sdr1_all = zeros(total, 3);
minor_sdr2_all = zeros(total, 3);

% Process all moment tensors
for eve = 1:total

    % -------------------------------------------------------------
    % Prepare full moment tensor
    MT_raw = zeros(1,6);
    for k = 1:6
        MT_raw(k) = mtlist{1,k}(eve);
    end
    max_val = max(abs(MT_raw));
    if max_val > 0 && (max_val >= 10 || max_val < 0.1)
        exponent = floor(log10(max_val));
        scale_factor = 10 ^ exponent;
        scale_str = sprintf(', scaled by 1e%+d', exponent);
    else
        exponent = 0;
        scale_factor = 1.0;
        scale_str = '';
    end
    mt_full_hrv = MT_raw / scale_factor;

    % -------------------------------------------------------------
    % Text label for outputs
    eve_num = sprintf('%0*d', num_digits, eve);
    eve_name = mtlist{1,7}{eve};
    eve_name = regexprep(eve_name, '\s+', '_');
    eve_name = regexprep(eve_name, '[^\w]', '');
    if ~isempty(eve_name)
        eve_name = sprintf('%s_%s', eve_num, eve_name);
    else
        eve_name = eve_num;
    end
    outfile = sprintf('%s_%s', timestamp, eve_name);

    disp('======================================')
    disp(eve_name)

    % -------------------------------------------------------------
    % Main calculation

    % Convert MT from Harvard (GCMT) to Aki & Richards notation
    [MTa] = hrv2ar(mt_full_hrv);

    % 3x3 matrix (Aki & Richards notation)
    MT3 = vec2ten(MTa);

    % Decompose MT into ISO, CLVD, DC
    [StrikesF, DipsF, RakesF, ISOF, CLVDF, DCF] = decomposition(MT3);

    % Decompose MT into ISO, Major_DC, and Minor_DC (by Hallo et al., 2017)
    [MT_iso, MT_dev, MT_maj, MT_min] = maj_min_dc_decomp(MT3);

    iso_trace_val = MT_iso(1, 1);

    if ~(any(MT_maj(:)) || any(MT_min(:)))
        if ~any(MT_iso(:))
            fprintf('WARNING: MT %s has zero moment tensor (skipped)!\n', eve_name);
        else
            max_orig = max(abs(eig(0.5 * (MT3 + MT3.'))));
            ISO = iso_trace_val / max_orig;
            fprintf('WARNING: MT %s is purely isotropic %g (skipped)!\n', eve_name, ISO);
        end
        continue
    end

    % Convert 3x3 Aki & Richards matrices to 1x6 Harvard vectors
    mt_dev_hrv = ar2hrv(ten2vec(MT_dev));
    mt_maj_hrv = ar2hrv(ten2vec(MT_maj));
    mt_min_hrv = ar2hrv(ten2vec(MT_min));

    % Decompose Full, Major, and Minor MTs to DC
    [Strikes0, Dips0, Rakes0, ISO0, CLVD0, DC0] = decomposition(MT_dev);
    [Strikes1, Dips1, Rakes1, ISO1, CLVD1, DC1] = decomposition(MT_maj);
    [Strikes2, Dips2, Rakes2, ISO2, CLVD2, DC2] = decomposition(MT_min);

    % Save Strike, Dip, Rake for joint output ASCII text files
    outcount = outcount + 1;
    major_sdr1_all(outcount, 1:3) = [Strikes1(1), Dips1(1), Rakes1(1)];
    major_sdr2_all(outcount, 1:3) = [Strikes1(2), Dips1(2), Rakes1(2)];
    minor_sdr1_all(outcount, 1:3) = [Strikes2(1), Dips2(1), Rakes2(1)];
    minor_sdr2_all(outcount, 1:3) = [Strikes2(2), Dips2(2), Rakes2(2)];

    % Ratio of scalar moments of Major and Minor DC MTs
    major_m0raw = max(abs(eig(MT_maj)));
    minor_m0raw = max(abs(eig(MT_min)));
    dev_m0raw = major_m0raw + minor_m0raw;
    Cdc1 = major_m0raw / dev_m0raw;
    Cdc2 = minor_m0raw / dev_m0raw;

    % Ratio of scalar moments of ISO, Major, and Minor DC MTs
    % M0 = M0_iso + M0_dev (Bowers and Hudson, 1999)
    iso_m0raw = abs(iso_trace_val);
    full_m0raw = iso_m0raw + dev_m0raw;
    iso_pct2 = 100 * iso_trace_val / full_m0raw;
    maj_pct2 = 100 * major_m0raw / full_m0raw;
    min_pct2 = 100 * minor_m0raw / full_m0raw;

    % Compute scalar seismic moments (M0)
    % M0 = M0_iso + M0_dev (Bowers and Hudson, 1999)
    M0_ful = (iso_m0raw + dev_m0raw) * scale_factor;
    M0_dev = dev_m0raw * scale_factor;
    M0_maj = major_m0raw * scale_factor;
    M0_min = minor_m0raw * scale_factor;

    % -------------------------------------------------------------
    % Display in MATLAB window
    if true
        disp('--------------------------------------')

        disp('INPUT MT:')
        % Moment Tensor in Harvard notation
        disp(['Full MT (Harvard', scale_str, '):'])
        disp(num2str(mt_full_hrv))

        % ISO / CLVD / DC decomposition
        disp('Full MT - ISO/CLVD/DC decomposition [%]:')
        disp([num2str(ISOF*100,'%6.1f'),' ', num2str(CLVDF*100,'%6.1f'), ' ', ...
            num2str(DCF*100,'%6.1f')] )
        disp('--------------------------------------')

        disp('DECOMPOSITION:')
        % Decomposed MT in Harvard notation
        disp(['Deviatoric MT (Harvard', scale_str, '):'])
        disp(num2str(mt_dev_hrv))
        disp(['Major DC MT (Harvard', scale_str, '):'])
        disp(num2str(mt_maj_hrv))
        disp(['Minor DC MT (Harvard', scale_str, '):'])
        disp(num2str(mt_min_hrv))

        % Strike / Dip / Rake
        disp('Deviatoric MT - Strike/Dip/Rake [deg]:')
        disp(num2str([Strikes0(1), Dips0(1), Rakes0(1)],'%6.1f '))
        disp(num2str([Strikes0(2), Dips0(2), Rakes0(2)],'%6.1f '))
        disp('Major DC - Strike/Dip/Rake [deg]:')
        disp(num2str([Strikes1(1), Dips1(1), Rakes1(1)],'%6.1f '))
        disp(num2str([Strikes1(2), Dips1(2), Rakes1(2)],'%6.1f '))
        disp('Minor DC - Strike/Dip/Rake [deg]:')
        disp(num2str([Strikes2(1), Dips2(1), Rakes2(1)],'%6.1f '))
        disp(num2str([Strikes2(2), Dips2(2), Rakes2(2)],'%6.1f '))

        % Scalar seismic moment ratio
        disp('Deviatoric MT - Scalar seismic moment ratio Major_DC/Minor_DC [%]:')
        disp([num2str(Cdc1*100,'%5.1f'),' vs ', num2str(Cdc2*100,'%5.1f')] )

        disp('Full MT - Scalar seismic moment ratio ISO/Major_DC/Minor_DC [%]:')
        disp([num2str(iso_pct2,'%5.1f'),' ', num2str(maj_pct2,'%5.1f'), ' ', ...
            num2str(min_pct2,'%5.1f')] )

        % Scalar seismic moments (M0), only for real-units MTs
        if exponent >= real_M0_exp
            disp('Scalar seismic moments M0 (in input units):')
            disp('Full MT, Deviatoric MT, Major DC MT, Minor DC MT')
            disp([num2str(M0_ful,'%.4e'), ' ', num2str(M0_dev,'%.4e'), ' ', ...
                num2str(M0_maj,'%.4e'), ' ', num2str(M0_min,'%.4e')])
        end
    end

    % -------------------------------------------------------------
    % Save in ASCII text file

    % Open text file for results
    fid = fopen(fullfile(resDir, [outfile,'_results.txt']),'w');

    fprintf(fid,'%s\r\n',['# DECOMPOSITION OF NON-DC MOMENT TENSOR INTO ', ...
        'MAJOR AND MINOR DC MOMENT TENSORS BY HALLO et al. (2017)']);
    fprintf(fid,'%s\r\n',['# Timestamp: ', char(timestamp),', Event: ', eve_name]);
    fprintf(fid,'%s\r\n','# ----------------------------------------------------');

    fprintf(fid,'%s\r\n','# INPUT MT:');
    % Moment Tensor in Harvard notation
    fprintf(fid,'%s\r\n',['# Full MT (Harvard', scale_str, '):']);
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_full_hrv);

    % ISO / CLVD / DC decomposition
    fprintf(fid,'%s\r\n','# Full MT - ISO/CLVD/DC decomposition [%]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', ISOF*100, CLVDF*100, DCF*100);
    fprintf(fid,'%s\r\n','# ----------------------------------------------------');

    fprintf(fid,'%s\r\n','# DECOMPOSITION:');
    % Decomposed MT in Harvard notation
    fprintf(fid,'%s\r\n',['# Deviatoric MT (Harvard', scale_str, '):']);
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_dev_hrv);
    fprintf(fid,'%s\r\n',['# Major DC MT (Harvard', scale_str, '):']);
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_maj_hrv);
    fprintf(fid,'%s\r\n',['# Minor DC MT (Harvard', scale_str, '):']);
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_min_hrv);

    % Strike / Dip / Rake
    fprintf(fid,'%s\r\n','# Deviatoric MT - Strike/Dip/Rake [deg]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes0(1), Dips0(1), Rakes0(1));
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes0(2), Dips0(2), Rakes0(2));
    fprintf(fid,'%s\r\n','# Major DC - Strike/Dip/Rake [deg]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes1(1), Dips1(1), Rakes1(1));
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes1(2), Dips1(2), Rakes1(2));
    fprintf(fid,'%s\r\n','# Minor DC - Strike/Dip/Rake [deg]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes2(1), Dips2(1), Rakes2(1));
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes2(2), Dips2(2), Rakes2(2));

    % Scalar seismic moment ratio
    fprintf(fid,'%s\r\n','# Deviatoric MT - Scalar seismic moment ratio Major_DC/Minor_DC [-]:');
    fprintf(fid,'%7.5f  %7.5f\r\n', Cdc1, Cdc2);

    fprintf(fid,'%s\r\n','# Full MT - Scalar seismic moment ratio ISO/Major_DC/Minor_DC [%]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', iso_pct2, maj_pct2, min_pct2);
    fprintf(fid,'%s\r\n','# ----------------------------------------------------');

    % Scalar seismic moments (M0), only for real-units MTs
    if exponent >= real_M0_exp
        fprintf(fid,'%s\r\n','# Scalar seismic moments M0 (in input units):');
        fprintf(fid,'%s\r\n','# Full MT, Deviatoric MT, Major DC MT, Minor DC MT');
        fprintf(fid, '%.4e  %.4e  %.4e  %.4e\r\n', M0_ful, M0_dev, M0_maj, M0_min);
    end

    % Close text file for results
    fclose(fid);

    % -------------------------------------------------------------
    % Plot results

    MT_sum = MT_maj + MT_min;

    % Figure of full input MT
    figure('Color', 'w')
    plotBB(MTa);
    title('Input full MT', 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    axis off
    filename = fullfile(resDir, [outfile,'_full_MT.png']);
    exportgraphics(gcf, filename, 'Resolution', DPI)

    % Figure of input deviatoric MT
    figure('Color', 'w')
    plotBB(ten2vec(MT_dev));
    title('Deviatoric MT', 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    axis off
    filename = fullfile(resDir, [outfile,'_deviatoric_MT.png']);
    exportgraphics(gcf, filename, 'Resolution', DPI)

    % Plot Major and Minor MT
    figure('Color', 'w')
    tileH = tiledlayout(1, 3, 'TileSpacing', 'none', 'Padding', 'compact');

    nexttile
    if Cdc1 > 0.01
        bb([Strikes1(1) Dips1(1) Rakes1(1)], 0.5, 0.5, Cdc1/2, 0, 'k')
    end
    title_txt = ['Major DC (',num2str(Cdc1*100,'%5.1f'),' %)'];
    title(title_txt, 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    set(gca,'XLim',[0 1])
    set(gca,'YLim',[0 1])
    axis off

    nexttile
    if Cdc2 > 0.01
        bb([Strikes2(1) Dips2(1) Rakes2(1)], 0.5, 0.5, Cdc2/2, 0, 'k')
    end
    title_txt = ['Minor DC (',num2str(Cdc2*100,'%5.1f'),' %)'];
    title(title_txt, 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    set(gca,'XLim',[0 1])
    set(gca,'YLim',[0 1])
    axis off

    nexttile
    plotBBclear(ten2vec(MT_sum));
    title('Total (100 %)', 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    axis off

    % Save figure
    filename = fullfile(resDir, [outfile,'_trinity_MT.png']);
    exportgraphics(gcf, filename, 'Resolution', DPI)

    % Close figures
    close all;
end

% Remove unused lines (skipped events)
major_sdr1_all = major_sdr1_all(1:outcount, :);
major_sdr2_all = major_sdr2_all(1:outcount, :);
minor_sdr1_all = minor_sdr1_all(1:outcount, :);
minor_sdr2_all = minor_sdr2_all(1:outcount, :);

% Save combined Major and Minor DC focal mechanisms
summary_outputs = {
    'major_DC_sdr1.txt', 'MAJOR', '1st nodal plane', major_sdr1_all
    'major_DC_sdr2.txt', 'MAJOR', '2nd nodal plane', major_sdr2_all
    'minor_DC_sdr1.txt', 'MINOR', '1st nodal plane', minor_sdr1_all
    'minor_DC_sdr2.txt', 'MINOR', '2nd nodal plane', minor_sdr2_all
};

for k = 1 : size(summary_outputs, 1)
    [suffix, kind, plane, rows] = summary_outputs{k, :};
    out_file = fullfile(resDir, [char(timestamp), '_', suffix]);

    fid = fopen(out_file, 'w');
    fprintf(fid,'%s\r\n',['# DECOMPOSITION OF NON-DC MOMENT TENSOR INTO ', ...
        'MAJOR AND MINOR DC MOMENT TENSORS BY HALLO et al. (2017)']);
    fprintf(fid, '# %s double-couple focal mechanisms (%s)\r\n', kind, plane);
    fprintf(fid,'%s\r\n','# Strike, Dip, Rake [deg]');
    for i = 1 : outcount
        fprintf(fid, '%7.2f  %7.2f  %7.2f\r\n', rows(i, 1:3));
    end
    fclose(fid);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [MT_iso, MT_dev, MT_maj, MT_min] = maj_min_dc_decomp(MT)
% MAJ_MIN_DC_DECOMP Determines ISO, Major_DC, and Minor_DC source components
% using definition by Hallo et al. (2017) from a 3x3 seismic moment tensor
% defined in Cartesian coordinates by Aki and Richards (North, East, Down).
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Author: Miroslav HALLO
% E-mail: hallo@karel.troja.mff.cuni.cz
% Tested with Matlab R2025b
% Method:
% Hallo, M., Asano, K., Gallovic, F. (2017): Bayesian inference and
%      interpretation of centroid moment tensors of the 2016 Kumamoto
%      earthquake sequence, Kyushu, Japan, Earth, Planets and Space, 69:134.
%      https://doi.org/10.1186/s40623-017-0721-4
%
% Copyright (C) 2026 Miroslav Hallo
%
% This program is published under the GNU General Public License (GNU GPL).
%
% This program is free software: you can modify it and/or redistribute it
% or any derivative version under the terms of the GNU General Public
% License as published by the Free Software Foundation, either version 3
% of the License, or (at your option) any later version.
%
% This code is distributed in the hope that it will be useful, but WITHOUT
% ANY WARRANTY. We would like to kindly ask you to acknowledge the authors
% and don't remove their names from the code.
%
% You should have received a copy of the GNU General Public License along
% with this program. If not, see <http://www.gnu.org/licenses/>.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% INPUT:
% MT - 3x3 symmetric moment tensor matrix (Aki and Richards)
%
% OUTPUT:
% MT_iso - Decomposed Isotropic (ISO) moment tensor
% MT_dev - Decomposed Deviatoric moment tensor
% MT_maj - Decomposed Major DC moment tensor
% MT_min - Decomposed Minor DC moment tensor
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Input validation
    if ~isnumeric(MT) || ~isreal(MT)
        error('maj_min_dc_decomp:InvalidInput', ...
              'Expected a real numeric matrix.');
    end
    if ~isequal(size(MT), [3, 3])
        error('maj_min_dc_decomp:InvalidSize', ...
              'Expected 3x3 matrix, got size [%s].', num2str(size(MT)));
    end
    if any(~isfinite(MT(:)))
        error('maj_min_dc_decomp:NonFiniteInput', ...
              'Input moment tensor contains NaN or Inf values.');
    end
    
    % Allocation
    MT_iso = zeros(3, 3);
    MT_dev = zeros(3, 3);
    MT_maj = zeros(3, 3);
    MT_min = zeros(3, 3);
    
    % Symmetrize moment tensor matrix (to be numerically safe)
    MT = 0.5 * (MT + MT.');
    
    % Check for zero matrix
    max_eig_MT = max(abs(eig(MT)));
    if max_eig_MT <= realmin('double')
        return
    end
    
    % Volumetric and deviatoric moment tensors
    trace_val = trace(MT) / 3;
    MT_iso = diag([trace_val, trace_val, trace_val]);
    MT_dev = MT - MT_iso;
    
    % Symmetrize moment tensor matrix (to be numerically safe)
    MT_dev = 0.5 * (MT_dev + MT_dev.');
    
    % Eigenvalues and eigenvectors of deviatoric tensor (not guaranteed sort order)
    [V, D] = eig(MT_dev);
    Lvect = diag(D);
    
    % Check if deviatoric part is zero (pure isotropic source)
    max_eig_dev = max(abs(Lvect));
    if max_eig_dev <= 100 * eps(max_eig_MT)
        return
    end
    
    % Sort eigenvalues and eigenvectors by absolute value (sorted descending)
    [~, Li] = sort(abs(Lvect), 'descend');
    %la1 = Lvect(Li(1)); % Lambda 1
    la2 = Lvect(Li(2)); % Lambda 2
    la3 = Lvect(Li(3)); % Lambda 3
    v1 = V(:, Li(1));   % Eigenvector 1
    v2 = V(:, Li(2));   % Eigenvector 2
    v3 = V(:, Li(3));   % Eigenvector 3
    
    % Major and Minor DC MTs (v1, v2, v3 are column vectors)
    MT_maj = la2 * (-(v1 * v1.') + (v2 * v2.'));
    MT_min = la3 * (-(v1 * v1.') + (v3 * v3.'));
end
