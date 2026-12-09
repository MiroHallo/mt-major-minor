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
FONT_SZ = 14;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Create directory for results
resDir = fullfile(projRoot, 'results_matlab');
if ~exist(resDir, 'dir')
    mkdir(resDir);
end

% Prepare timestamp
timestamp = datetime('now', 'Format', 'yyyyMMdd_HHmmss');

% Read file with Moment Tensors
try
    fid = fopen(mt_file,'r');
    mtlist = textscan(fid,'%f %f %f %f %f %f %[^\n]', 'CommentStyle', '#');
    fclose(fid);
catch
    mtlist = [];
end
total = length(mtlist{1,1});
num_digits = max(numel(num2str(total)), 2);
if total == 0
    disp("ERROR: No moment tensors in the input file")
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

    % Full Moment Tensor
    MT = zeros(1,6);
    for k = 1:6
        MT(k) = mtlist{1,k}(eve);
    end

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

    disp('--------------------------------------')
    disp(eve_name)

    % Convert MT from Harvard (GCMT) to Aki & Richards notation
    [MTa] = hrv2ar(MT);

    % 3x3 matrix (Aki & Richards notation)
    MT3 = vec2ten(MTa);

    % Check zero MT
    max_eig_MT = max(abs(eig(MT3)));
    if max_eig_MT == 0
        disp("WARNING: MT has zero moment tensor (skipped)!")
        close all;
        continue
    end

    % Decompose full MT
    [StrikesF, DipsF, RakesF, ISOF, CLVDF, DCF] = decomposition(MT3);

    % Remove ISO
    Trace = trace(MT3) / 3;
    ISO = Trace / max_eig_MT;
    MT3 = MT3 - diag([Trace Trace Trace]);

    % Check if deviatoric part is zero (pure ISO)
    max_eig_dev = max(abs(eig(MT3)));
    if max_eig_dev <= 100 * eps(max_eig_MT)
        disp("WARNING: MT is purely isotropic (skipped)!")
        close all;
        continue
    end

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
    plotBB(ten2vec(MT3));
    title('Input deviatoric MT', 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    axis off
    filename = fullfile(resDir, [outfile,'_deviatoric_MT.png']);
    exportgraphics(gcf, filename, 'Resolution', DPI)

    % Eigenvalues and eigenvectors
    [V, D] = eig(MT3);

    % Sort eigenvalues and eigenvectors
    Lvect = [D(1,1), D(2,2), D(3,3)];
    disp('Input deviatoric MT eigenvalues:')
    disp(num2str(Lvect))
    [L, Li] = sort(abs(Lvect),'descend');
    La1 = D(Li(1), Li(1));  % Lambda 1
    La2 = D(Li(2), Li(2));  % Lambda 2
    La3 = D(Li(3), Li(3));  % Lambda 3
    v1 = V(:, Li(1));  % Eigenvector 1
    v2 = V(:, Li(2));  % Eigenvector 2
    v3 = V(:, Li(3));  % Eigenvector 3

    % Major and Minor DC MTs (definition by Hallo et al., 2017, 2019)
    MTmaj = La2*(- v1*v1' + v2*v2');  % Major DC
    MTmin = La3*(- v1*v1' + v3*v3');  % Minor DC

    % Convert 3x3 Aki & Richards matrices to 1x6 Harvard vectors
    mt_dev_hrv = ar2hrv(ten2vec(MT3));
    mt_maj_hrv = ar2hrv(ten2vec(MTmaj));
    mt_min_hrv = ar2hrv(ten2vec(MTmin));

    % Open text file for results
    fid = fopen(fullfile(resDir, [outfile,'_results.txt']),'w');

    % Display decomposed MT in Harvard notation
    disp('Input full MT (Harvard):')
    disp(num2str(MT))
    disp('Input deviatoric MT (Harvard):')
    disp(num2str(mt_dev_hrv))
    disp('Major DC MT (Harvard):')
    disp(num2str(mt_maj_hrv))
    disp('Minor DC MT (Harvard):')
    disp(num2str(mt_min_hrv))

    % Save decomposed MT in Harvard notation
    fprintf(fid,'%s\r\n','# Input full MT (Harvard):');
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', MT);
    fprintf(fid,'%s\r\n','# Input deviatoric MT (Harvard):');
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_dev_hrv);
    fprintf(fid,'%s\r\n','# Major DC MT (Harvard):');
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_maj_hrv);
    fprintf(fid,'%s\r\n','# Minor DC MT (Harvard):');
    fprintf(fid,'%9.6f  %9.6f  %9.6f  %9.6f  %9.6f  %9.6f\r\n', mt_min_hrv);

    % Decompose Full, Major, and Minor MTs to DC
    [Strikes0, Dips0, Rakes0, ISO0, CLVD0, DC0] = decomposition(MT3);
    [Strikes1, Dips1, Rakes1, ISO1, CLVD1, DC1] = decomposition(MTmaj);
    [Strikes2, Dips2, Rakes2, ISO2, CLVD2, DC2] = decomposition(MTmin);

    % Save Strike, Dip, Rake for joint output ASCII text files
    outcount = outcount + 1;
    major_sdr1_all(outcount, 1:3) = [Strikes1(1), Dips1(1), Rakes1(1)];
    major_sdr2_all(outcount, 1:3) = [Strikes1(2), Dips1(2), Rakes1(2)];
    minor_sdr1_all(outcount, 1:3) = [Strikes2(1), Dips2(1), Rakes2(1)];
    minor_sdr2_all(outcount, 1:3) = [Strikes2(2), Dips2(2), Rakes2(2)];

    % Display Full, Major, and Minor DC results
    disp('Input deviatoric MT - Strike/Dip/Rake [deg]:')
    disp(num2str([Strikes0(1), Dips0(1), Rakes0(1)],'%6.1f '))
    disp(num2str([Strikes0(2), Dips0(2), Rakes0(2)],'%6.1f '))
    disp('Major DC - Strike/Dip/Rake [deg]:')
    disp(num2str([Strikes1(1), Dips1(1), Rakes1(1)],'%6.1f '))
    disp(num2str([Strikes1(2), Dips1(2), Rakes1(2)],'%6.1f '))
    disp('Minor DC - Strike/Dip/Rake [deg]:')
    disp(num2str([Strikes2(1), Dips2(1), Rakes2(1)],'%6.1f '))
    disp(num2str([Strikes2(2), Dips2(2), Rakes2(2)],'%6.1f '))

    % Save Full, Major, and Minor DC results
    fprintf(fid,'%s\r\n','# Input deviatoric MT - Strike/Dip/Rake [deg]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes0(1), Dips0(1), Rakes0(1));
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes0(2), Dips0(2), Rakes0(2));
    fprintf(fid,'%s\r\n','# Major DC - Strike/Dip/Rake [deg]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes1(1), Dips1(1), Rakes1(1));
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes1(2), Dips1(2), Rakes1(2));
    fprintf(fid,'%s\r\n','# Minor DC - Strike/Dip/Rake [deg]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes2(1), Dips2(1), Rakes2(1));
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', Strikes2(2), Dips2(2), Rakes2(2));

    % Display ISO / CLVD / DC decomposition
    disp('Input full MT - ISO/CLVD/DC [%]:')
    disp([num2str(ISOF*100,'%6.1f'),' ', num2str(CLVDF*100,'%6.1f'), ' ', ...
        num2str(DCF*100,'%6.1f')] )
    disp('Input deviatoric MT - ISO/CLVD/DC [%]:')
    disp([num2str(ISO0*100,'%6.1f'),' ', num2str(CLVD0*100,'%6.1f'), ' ', ...
        num2str(DC0*100,'%6.1f')] )

    % Save ISO / CLVD / DC decomposition
    fprintf(fid,'%s\r\n','# Input full MT - ISO/CLVD/DC [%]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', ISOF*100, CLVDF*100, DCF*100);
    fprintf(fid,'%s\r\n','# Input deviatoric MT - ISO/CLVD/DC [%]:');
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', ISO0*100, CLVD0*100, DC0*100);

    % Ratio of scalar moments of Major and Minor DC MTs
    Cdc1 = max(abs(eig(MTmaj)));
    Cdc2 = max(abs(eig(MTmin)));
    N = Cdc1 + Cdc2;
    Cdc1 = Cdc1 / N;
    Cdc2 = Cdc2 / N;

    % Display ratio of scalar moments
    disp('Scalar seismic moment ratio of Major and Minor MTs [%]:')
    disp([num2str(Cdc1*100,'%5.1f'),' vs ', num2str(Cdc2*100,'%5.1f')] )

    % Save ratio of scalar moments
    fprintf(fid,'%s\r\n','# Scalar seismic moment ratio of Major and Minor MTs:');
    fprintf(fid,'%7.5f  %7.5f\r\n', Cdc1, Cdc2);

    % Close text file for results
    fclose(fid);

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
    plotBBclear(ten2vec(MT3));
    title('Deviatoric non-DC', 'FontWeight', 'normal', 'FontSize', FONT_SZ)
    axis equal
    axis off

    % Save figure
    filename = fullfile(resDir, [outfile,'_trinity_MT.png']);
    exportgraphics(gcf, filename, 'Resolution', DPI)

    % Close figures
    close all;
end

% Save combined Major and Minor DC focal mechanisms
major_sdr1_all = major_sdr1_all(1:outcount, :);
major_sdr2_all = major_sdr2_all(1:outcount, :);
minor_sdr1_all = minor_sdr1_all(1:outcount, :);
minor_sdr2_all = minor_sdr2_all(1:outcount, :);

fid = fopen(fullfile(resDir, [char(timestamp),'_major_DC_sdr1.txt']),'w');
fprintf(fid,'%s\r\n','# MAJOR double-couple focal mechanisms (1st nodal plane)');
fprintf(fid,'%s\r\n','# Strike, Dip, Rake [deg]');
for i = 1 : outcount
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', major_sdr1_all(i, 1:3));
end
fclose(fid);

fid = fopen(fullfile(resDir, [char(timestamp),'_major_DC_sdr2.txt']),'w');
fprintf(fid,'%s\r\n','# MAJOR double-couple focal mechanisms (2nd nodal plane)');
fprintf(fid,'%s\r\n','# Strike, Dip, Rake [deg]');
for i = 1 : outcount
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', major_sdr2_all(i, 1:3));
end
fclose(fid);

fid = fopen(fullfile(resDir, [char(timestamp),'_minor_DC_sdr1.txt']),'w');
fprintf(fid,'%s\r\n','# MINOR double-couple focal mechanisms (1st nodal plane)');
fprintf(fid,'%s\r\n','# Strike, Dip, Rake [deg]');
for i = 1 : outcount
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', minor_sdr1_all(i, 1:3));
end
fclose(fid);

fid = fopen(fullfile(resDir, [char(timestamp),'_minor_DC_sdr2.txt']),'w');
fprintf(fid,'%s\r\n','# MINOR double-couple focal mechanisms (2nd nodal plane)');
fprintf(fid,'%s\r\n','# Strike, Dip, Rake [deg]');
for i = 1 : outcount
    fprintf(fid,'%7.2f  %7.2f  %7.2f\r\n', minor_sdr2_all(i, 1:3));
end
fclose(fid);
