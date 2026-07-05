%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Combined Hip ROM Analysis - Forward (11,13,34) and Backward (12,33,32)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc; clear; close all;

%% Global plot font sizes
set(groot, 'DefaultAxesFontSize', 14);
set(groot, 'DefaultLegendFontSize', 12);
set(groot, 'DefaultAxesTitleFontSizeMultiplier', 1.2);
set(groot, 'DefaultAxesLabelFontSizeMultiplier', 1.1);

%% Material properties
[consti_data,Eb,Es,sigmab,sigmas,rho_b,rho_s] = material_lib('Carbon_Rod','Elastic_cord');
material{1} = 'linear_elastic';
material{2} = 1;

thick        = 1e-3;
hollow_solid = 1;
c_b          = 0.1;
c_s          = 0.1;
substep      = 10;
lumped       = 0;
saveimg      = 0;
savedata     = 0;
savevideo    = 1;
gravity      = 1;
savePath     = fullfile(fileparts(mfilename('fullpath')), 'data_temp');
if ~exist(savePath, 'dir'), mkdir(savePath); end   % <-- add this


%% Geometry and connectivity
small_l      = 0.092*2;
long_l       = 0.200*2;
edge_radius  = 0.060*2;
delta_length = 0.01*2;

N = top_snelson(edge_radius, long_l);
N = [N joint_bar_nodes(small_l, N,delta_length)];
N = [N bottom_snelson(edge_radius, long_l, N, delta_length)];

C_b_in = [1 6; 2 4; 3 5];
C_b_in = [C_b_in; 7 8];
C_b_in = [C_b_in; 9 14; 10 12; 11 13];
C_b    = tenseg_ind2C(C_b_in, N);

C_s_in = [4 5; 5 6; 6 4; 1 4; 2 5; 3 6];
C_s_in = [C_s_in; 4 7; 5 7; 6 7];
C_s_in = [C_s_in; 7 9; 7 10; 7 11];
C_s_in = [C_s_in; 8 9; 8 10; 8 11];
C_s_in = [C_s_in; 8 4; 8 5; 8 6];
C_s_in = [C_s_in; 9 10; 10 11; 11 9; 12 13; 13 14; 14 12; 9 12; 10 13; 11 14];
C_s_in = [C_s_in; 4 9; 5 10; 6 11];
C_s_in = [C_s_in; 4 11; 5 9; 6 10];
C_s    = tenseg_ind2C(C_s_in, N);

C       = [C_b; C_s];
[ne,nn] = size(C);

tenseg_plot(N, C_b, C_s);
title('Snelson');

%% Group information
gr = {(1:3);(4);(5:7);(8:10);(11:13);(14:16);(17:19);(20:22);(23:25);(26:28);(29:31);(32:34);(35:37);(38:40)};
Gp = tenseg_str_gp(gr, C);

%% Boundary constraints - top 3 nodes only (used for both prestress and ROM simulation)
pinned_X = (1:3)'; pinned_Y = (1:3)'; pinned_Z = (1:3)';
[Ia_pre, ~, ~, b_rom] = tenseg_boundary(pinned_X, pinned_Y, pinned_Z, nn);

%% Prestress design - equilibrium matrix uses top-only boundary
[A_1a,A_1ag,A_2a,A_2ag,l,l_gp] = tenseg_equilibrium_matrix1(N, C, Gp, Ia_pre);
l
[U1,U2,V1,V2,S1]                = tenseg_svd(A_1ag);

%% find q_gp: max-min prestress on passive members; active cables (groups 13-14) near-zero

n_modes   = size(V2, 2);
n_gp      = size(V2, 1);
n_bar_gp  = 3;
n_act_gp  = 2;
eps_act   = 1e-4;

bar_rows = 1 : n_bar_gp;
str_rows = n_bar_gp+1 : n_gp-n_act_gp;
act_rows = n_gp-n_act_gp+1 : n_gp;

n_bar = numel(bar_rows);
n_str = numel(str_rows);
n_act = numel(act_rows);

f = [zeros(n_modes, 1); -1];

A_str    = [-V2(str_rows, :),  ones(n_str, 1)];
b_str    = zeros(n_str, 1);

A_bar    = [ V2(bar_rows, :),  ones(n_bar, 1)];
b_bar    = zeros(n_bar, 1);

A_act_hi = [ V2(act_rows, :), zeros(n_act, 1)];   b_act_hi = eps_act * ones(n_act, 1);
A_act_lo = [-V2(act_rows, :), zeros(n_act, 1)];   b_act_lo = zeros(n_act, 1);

A_all = [A_str; A_bar; A_act_hi; A_act_lo];
b_all = [b_str; b_bar; b_act_hi; b_act_lo];

lb = [-ones(n_modes, 1); 0];
ub = [ ones(n_modes, 1); Inf];

xopt = linprog(f, A_all, b_all, [], [], lb, ub);

if isempty(xopt)
    error('linprog failed: no feasible prestress found. Try relaxing eps_act.');
end

z     = xopt(1:n_modes);
gamma = xopt(end);
fprintf('Max-min margin gamma:         %.2e\n', gamma);
fprintf('Active cable group tensions:  %.2e  %.2e\n', V2(act_rows(1),:)*z, V2(act_rows(2),:)*z);

z    = z / norm(z);
q_gp = V2 * z;
q    = Gp * q_gp;
t    = diag(l) * q;
t_gp = pinv(Gp) * t;

q_gp

%% Material initial conditions
D_o      = 0.01;
D_i      = D_o - 2*thick;
A_bar    = 0.25*pi*(D_o^2 - D_i^2);
A_string = 1e-6;

nb      = size(C_b, 1);
index_b = 1:nb;
index_s = nb+1:ne;

A   = [A_bar    * ones(nb,    1); A_string * ones(ne-nb, 1)];
E   = [Eb       * ones(nb,    1); Es       * ones(ne-nb, 1)];
rho = [rho_b    * ones(nb,    1); rho_s    * ones(ne-nb, 1)];

%% Prestress scale
min_valid_scale = 10000;
z    = z * min_valid_scale;
q_gp = V2 * z
q    = Gp * q_gp
l
t    = diag(l) * q;
t_gp = pinv(Gp) * t;

%% Shared ROM setup
node_ids     = [12, 13, 14];
top_nodes    = [9, 10, 11];
bottom_nodes = [12, 13, 14];
node_markers = {'o', 's', '^'};
node_colors  = [0.85 0.10 0.10;
                0.10 0.60 0.10;
                0.10 0.30 0.85];
ind_w   = []; w    = [];
ind_dnb = []; dnb0 = [];

%% Output directory
script_dir = fileparts(mfilename('fullpath'));
run_stamp  = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
save_dir   = fullfile(script_dir, 'ROM_analysis_graphs', run_stamp);
mkdir(save_dir);
fprintf('Saving all results to: %s\n', save_dir);

%% Individual cable prestress sweep - y-z ROM - Forward


ind_dl0 = (37:38);  dl0  = -0.1*ones(2,1);
node_ids = [12, 13, 14]; 

cable_indices      = index_s;
n_cables           = numel(cable_indices);
scale_factors_cab  = linspace(1.0, 1.5, 6);
node_markers_cab   = {'o', 's', '^'};

endpoint_y_cab = zeros(numel(node_ids), numel(scale_factors_cab), n_cables);
endpoint_z_cab = zeros(numel(node_ids), numel(scale_factors_cab), n_cables);

for ci = 1:n_cables

    cable_elem = cable_indices(ci);
    colors_ci  = parula(numel(scale_factors_cab));

    figure; hold on;
    title(sprintf('y-z ROM of Nodes 12-14 - Cable %d Prestress Sweep', cable_elem));

    for si = 1:numel(scale_factors_cab)

        q_i             = q;
        q_i(cable_elem) = q(cable_elem) * scale_factors_cab(si);

        t_i    = diag(l) * q_i;
        l0_i   = E.*A.*l ./ (t_i + E.*A);
        mass_i = rho .* A .* l0_i;

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b_rom, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        n_t_i   = data_out_i.n_out;
        N_final = reshape(n_t_i(:, end), 3, nn);

        for ni = 1:numel(node_ids)
            nid = node_ids(ni);
            endpoint_y_cab(ni, si, ci) = N_final(2, nid) * 1000;
            endpoint_z_cab(ni, si, ci) = N_final(3, nid) * 1000;
        end

        for nid = node_ids
            y_traj = n_t_i(3*nid-1, :) * 1000;
            z_traj = n_t_i(3*nid,   :) * 1000;
            dy = diff(y_traj);
            dz = diff(z_traj);
            quiver(y_traj(1:end-1), z_traj(1:end-1), dy, dz, 0, ...
                   'Color', colors_ci(si,:), 'MaxHeadSize', 0.5, ...
                   'DisplayName', sprintf('Node %d | %.2fx', nid, scale_factors_cab(si)));
            plot(y_traj(1), z_traj(1), '.', 'Color', colors_ci(si,:), ...
                 'MarkerSize', 8, 'HandleVisibility', 'off');
        end

    end

    xlabel('y (mm)'); ylabel('z (mm)');
    legend('Location', 'best');
    hold off;
    exportgraphics(gcf, fullfile(save_dir, sprintf('ROM_yz_cable%02d.png', cable_elem)), 'Resolution', 300);
    close(gcf);

end

%% Endpoint trend - individual cables - Forward

cable_colors = hsv(n_cables);

figure; hold on;
for ci = 1:n_cables
    cable_elem = cable_indices(ci);
    for ni = 1:numel(node_ids)
        y_trend = squeeze(endpoint_y_cab(ni, :, ci));
        z_trend = squeeze(endpoint_z_cab(ni, :, ci));

        plot(y_trend, z_trend, '-', ...
             'Color', cable_colors(ci,:), 'LineWidth', 1.5, ...
             'HandleVisibility', 'off');

        % Only add legend entry for first node of each cable
        if ni == 1
            vis = 'on';
        else
            vis = 'off';
        end
        scatter(y_trend, z_trend, 80, cable_colors(ci,:), ...
                node_markers_cab{ni}, 'filled', ...
                'DisplayName', sprintf('Cable %d', cable_elem), ...
                'HandleVisibility', vis);
    end
end

xlabel('y (mm)'); ylabel('z (mm)');
title('Endpoint trend in y-z plane for Forward Motion - individual cable prestress sweep 1.0->1.5x');
leg = legend('Location', 'best', 'NumColumns', 4, 'FontSize', 11);
grid on; axis equal; hold off;
exportgraphics(gcf, fullfile(save_dir, 'forward_endpoint_trend_yz_cables.png'), 'Resolution', 300);
close(gcf);

%% Individual cable prestress sweep - y-z ROM - Backward


ind_dl0 = [(36);(39)];  dl0  = -0.1*ones(2,1);
node_ids = [12, 13, 14]; 

cable_indices      = index_s;
n_cables           = numel(cable_indices);
scale_factors_cab  = linspace(1.0, 1.5, 6);
node_markers_cab   = {'o', 's', '^'};

endpoint_y_cab = zeros(numel(node_ids), numel(scale_factors_cab), n_cables);
endpoint_z_cab = zeros(numel(node_ids), numel(scale_factors_cab), n_cables);

for ci = 1:n_cables

    cable_elem = cable_indices(ci);
    colors_ci  = parula(numel(scale_factors_cab));

    figure; hold on;
    title(sprintf('y-z ROM of Nodes 12-14 - Cable %d Prestress Sweep', cable_elem));

    for si = 1:numel(scale_factors_cab)

        q_i             = q;
        q_i(cable_elem) = q(cable_elem) * scale_factors_cab(si);

        t_i    = diag(l) * q_i;
        l0_i   = E.*A.*l ./ (t_i + E.*A);
        mass_i = rho .* A .* l0_i;

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b_rom, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        n_t_i   = data_out_i.n_out;
        N_final = reshape(n_t_i(:, end), 3, nn);

        for ni = 1:numel(node_ids)
            nid = node_ids(ni);
            endpoint_y_cab(ni, si, ci) = N_final(2, nid) * 1000;
            endpoint_z_cab(ni, si, ci) = N_final(3, nid) * 1000;
        end

        for nid = node_ids
            y_traj = n_t_i(3*nid-1, :) * 1000;
            z_traj = n_t_i(3*nid,   :) * 1000;
            dy = diff(y_traj);
            dz = diff(z_traj);
            quiver(y_traj(1:end-1), z_traj(1:end-1), dy, dz, 0, ...
                   'Color', colors_ci(si,:), 'MaxHeadSize', 0.5, ...
                   'DisplayName', sprintf('Node %d | %.2fx', nid, scale_factors_cab(si)));
            plot(y_traj(1), z_traj(1), '.', 'Color', colors_ci(si,:), ...
                 'MarkerSize', 8, 'HandleVisibility', 'off');
        end

    end

    xlabel('y (mm)'); ylabel('z (mm)');
    legend('Location', 'best');
    hold off;
    exportgraphics(gcf, fullfile(save_dir, sprintf('ROM_yz_cable%02d.png', cable_elem)), 'Resolution', 300);
    close(gcf);

end

%% Endpoint trend - individual cables - backward

cable_colors = hsv(n_cables);

figure; hold on;
for ci = 1:n_cables
    cable_elem = cable_indices(ci);
    for ni = 1:numel(node_ids)
        y_trend = squeeze(endpoint_y_cab(ni, :, ci));
        z_trend = squeeze(endpoint_z_cab(ni, :, ci));

        plot(y_trend, z_trend, '-', ...
             'Color', cable_colors(ci,:), 'LineWidth', 1.5, ...
             'HandleVisibility', 'off');

        % Only add legend entry for first node of each cable
        if ni == 1
            vis = 'on';
        else
            vis = 'off';
        end
        scatter(y_trend, z_trend, 80, cable_colors(ci,:), ...
                node_markers_cab{ni}, 'filled', ...
                'DisplayName', sprintf('Cable %d', cable_elem), ...
                'HandleVisibility', vis);
    end
end

xlabel('y (mm)'); ylabel('z (mm)');
title('Endpoint trend in y-z plane for backward motion- individual cable prestress sweep 1.0->1.5x');
leg = legend('Location', 'best', 'NumColumns', 4, 'FontSize', 11);
grid on; axis equal; hold off;
exportgraphics(gcf, fullfile(save_dir, 'backward_endpoint_trend_yz_cables.png'), 'Resolution', 300);
close(gcf);




%% ------------------------------------------------------------------
%% Forward / Backward trajectory - Base case plotter

mid_nodes_traj    = [9, 10, 11];
bottom_nodes_traj = [12, 13, 14];

traj_dirs = struct( ...
    'label',   {'Forward', 'Backward'}, ...
    'ind_dl0', {(37:38)', [36;39]} );

%% Base element rest lengths and mass (needed for trajectory block)
l0   = E .* A .* l ./ (t + E .* A);
mass = rho .* A .* l0;

for di = 1:numel(traj_dirs)

    ind_dl0_traj = traj_dirs(di).ind_dl0;
    dl0_traj     = -0.6 * l0(ind_dl0_traj);

    [w_t_traj, dnb_t_traj, l0_t_traj, Ia_traj, Ib_traj] = tenseg_load_prestress( ...
        substep, [], [], [], [], ind_dl0_traj, dl0_traj, ...
        l0, b_rom, gravity, [0;0;-9.8], C, mass);

    data_traj.N=N; data_traj.C=C; data_traj.ne=ne; data_traj.nn=nn;
    data_traj.Ia=Ia_traj; data_traj.Ib=Ib_traj;
    data_traj.E=E; data_traj.A=A; data_traj.l0=l0;
    data_traj.index_b=index_b; data_traj.index_s=index_s;
    data_traj.consti_data=consti_data; data_traj.material=material;
    data_traj.w_t=w_t_traj; data_traj.dnb_t=dnb_t_traj; data_traj.l0_t=l0_t_traj;
    data_traj.substep=substep;

    data_out_traj = static_solver2(data_traj);
    n_t_traj      = data_out_traj.n_out;
    n_steps_traj  = size(n_t_traj, 2);

    figure; hold on;
    title(sprintf('%s trajectory - Base Case', ...
        traj_dirs(di).label));

    % Mechanism in grey - first step faint, last step darker
    grey_steps = [1, n_steps_traj];
    for s = grey_steps
        Nf      = reshape(n_t_traj(:, s), 3, nn);
        is_final = (s == n_steps_traj);

        if is_final
            col_bar_g = [0.05 0.05 0.05]; alpha_bar_g = 0.55;
            col_str_g = [0.15 0.15 0.45]; alpha_str_g = 0.55;
            col_nd_g  = [0.10 0.10 0.10]; alpha_nd_g  = 0.65;
        else
            col_bar_g = [0.3 0.3 0.3]; alpha_bar_g = 0.15;
            col_str_g = [0.4 0.4 0.8]; alpha_str_g = 0.15;
            col_nd_g  = [0.4 0.4 0.4]; alpha_nd_g  = 0.20;
        end

        for e = 1:size(C_b, 1)
            h_n  = find(C_b(e,:) ==  1);
            ti_n = find(C_b(e,:) == -1);
            hl = plot([Nf(2,ti_n) Nf(2,h_n)]*1000, ...
                    [Nf(3,ti_n) Nf(3,h_n)]*1000, ...
                    '-', 'Color', col_bar_g, 'LineWidth', 2.0, 'HandleVisibility', 'off');
            hl.Color(4) = alpha_bar_g;
        end
        for e = 1:size(C_s, 1)
            h_n  = find(C_s(e,:) ==  1);
            ti_n = find(C_s(e,:) == -1);
            hl = plot([Nf(2,ti_n) Nf(2,h_n)]*1000, ...
                    [Nf(3,ti_n) Nf(3,h_n)]*1000, ...
                    '-', 'Color', col_str_g, 'LineWidth', 1.0, 'HandleVisibility', 'off');
            hl.Color(4) = alpha_str_g;
        end
        for nd = 1:nn
            hl = plot(Nf(2,nd)*1000, Nf(3,nd)*1000, '.', ...
                    'Color', col_nd_g, 'MarkerSize', 12, 'HandleVisibility', 'off');
            hl.Color(4) = alpha_nd_g;
        end
    end

    % Solid centroid line (mid nodes 9-11 -> bottom nodes 12-14) at every step
    colors_step = parula(n_steps_traj);
    for s = 1:n_steps_traj
        Nf     = reshape(n_t_traj(:, s), 3, nn);
        cy_mid = mean(Nf(2, mid_nodes_traj))    * 1000;
        cz_mid = mean(Nf(3, mid_nodes_traj))    * 1000;
        cy_bot = mean(Nf(2, bottom_nodes_traj)) * 1000;
        cz_bot = mean(Nf(3, bottom_nodes_traj)) * 1000;

        plot([cy_mid cy_bot], [cz_mid cz_bot], '-', 'Color', colors_step(s,:), ...
            'LineWidth', 2, 'DisplayName', sprintf(' Actuation Step %d', s));
        plot(cy_mid, cz_mid, '^', 'Color', colors_step(s,:), 'MarkerSize', 7, ...
            'MarkerFaceColor', colors_step(s,:), 'HandleVisibility', 'off');
        plot(cy_bot, cz_bot, 'o', 'Color', colors_step(s,:), 'MarkerSize', 7, ...
            'MarkerFaceColor', colors_step(s,:), 'HandleVisibility', 'off');
    end

    xlabel('y (mm)'); ylabel('z (mm)'); legend('Location','best');
    grid on; axis equal; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('trajectory_centroid_line_%s.png', traj_dirs(di).label)), 'Resolution', 300);

end


% =========================================================================
%% DIRECTION LOOP - runs Forward then Backward sequentially for selected groups
% =========================================================================

directions = struct( ...
    'label',       {'Forward', 'Backward'}, ...
    'cables',      {[11;13;34], [12;33;32]}, ...
    'ind_dl0',     {(37:38)', [36;39]}, ...
    'scale_max',   {1.5, 1.45}, ...
    'n_scales',    {11, 10}, ...
    'file_suffix', {'11_13_34', '12_33_32'} ...
);

for dir_idx = 1:numel(directions)

    D_cfg       = directions(dir_idx);
    act_cables  = D_cfg.cables;
    ind_dl0     = D_cfg.ind_dl0;
    % dl0         = -0.04 * ones(numel(ind_dl0), 1);
    scale_factors     = linspace(1.0, D_cfg.scale_max, D_cfg.n_scales);
    scale_factors_ang = scale_factors;
    suffix      = D_cfg.file_suffix;

    fprintf('\n========== %s direction (cables %s) ==========\n', ...
        D_cfg.label, num2str(act_cables'));

    %% Base element rest lengths and mass for this direction
    l0   = E .* A .* l ./ (t + E .* A);
    mass = rho .* A .* l0;
    dl0         = -0.9*l0(ind_dl0);

    %% Base equilibrium for this direction
    [w_t, dnb_t, l0_t, Ia_new, Ib_new] = tenseg_load_prestress( ...
        substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
        l0, b_rom, gravity, [0;0;-9.8], C, mass);

    data_base.N=N; data_base.C=C; data_base.ne=ne; data_base.nn=nn;
    data_base.Ia=Ia_new; data_base.Ib=Ib_new;
    data_base.E=E; data_base.A=A; data_base.l0=l0;
    data_base.index_b=index_b; data_base.index_s=index_s;
    data_base.consti_data=consti_data; data_base.material=material;
    data_base.w_t=w_t; data_base.dnb_t=dnb_t; data_base.l0_t=l0_t;
    data_base.substep=substep;

    data_out_base = static_solver2(data_base);
    n_t_base      = data_out_base.n_out;

    %% Make video for this base state
    name = fullfile(savePath, sprintf('tower_%s_slack_%d_%s', ...
        material{1}, material{2}, D_cfg.label));
    tenseg_video_slack(n_t_base, C_b, C_s, l0_t, index_s, [], [90,0], [], ...
        min(substep,50), name, savevideo, material{2});

    %% ------------------------------------------------------------------
    %% Sweep 1 - y-z trajectory of nodes 12-14
    %% ------------------------------------------------------------------

    colors_sweep = parula(numel(scale_factors));
    endpoint_y   = zeros(numel(node_ids), numel(scale_factors));
    endpoint_z   = zeros(numel(node_ids), numel(scale_factors));

    figure; hold on;
    title(sprintf('y-z trajectory of Nodes 12-14 - %s: Cables %s sweep', ...
        D_cfg.label, num2str(act_cables')));

    for si = 1:numel(scale_factors)

        q_i             = q;
        q_i(act_cables) = q(act_cables) * scale_factors(si);
        t_i    = diag(l) * q_i;
        l0_i   = E .* A .* l ./ (t_i + E .* A);
        mass_i = rho .* A .* l0_i;

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b_rom, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        n_t_i   = data_out_i.n_out;
        N_final = reshape(n_t_i(:, end), 3, nn);

        for ni = 1:numel(node_ids)
            nid = node_ids(ni);
            endpoint_y(ni, si) = N_final(2, nid) * 1000;
            endpoint_z(ni, si) = N_final(3, nid) * 1000;
        end

        for ni = 1:numel(node_ids)
            nid    = node_ids(ni);
            y_traj = n_t_i(3*nid-1, :) * 1000;
            z_traj = n_t_i(3*nid,   :) * 1000;
            dy = diff(y_traj); dz = diff(z_traj);
            hvis = 'off'; if ni == 1; hvis = 'on'; end
            quiver(y_traj(1:end-1), z_traj(1:end-1), dy, dz, 0, ...
                'Color', colors_sweep(si,:), 'MaxHeadSize', 0.5, ...
                'DisplayName', sprintf('%.2fx', scale_factors(si)), ...
                'HandleVisibility', hvis);
            plot(y_traj(1), z_traj(1), node_markers{ni}, ...
                'Color', colors_sweep(si,:), 'MarkerSize', 6, ...
                'HandleVisibility', 'off');
        end

    end

    xlabel('y (mm)'); ylabel('z (mm)'); legend('Location','best'); grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('trajectory_yz_cables_%s.png', suffix)), 'Resolution', 300);

    %% Endpoint trend
    figure; hold on;
    title(sprintf('Endpoint trend y-z - %s: Cables %s sweep 1.0->%.1fx', ...
        D_cfg.label, num2str(act_cables'), D_cfg.scale_max));

    for ni = 1:numel(node_ids)
        y_trend = endpoint_y(ni, :);
        z_trend = endpoint_z(ni, :);
        plot(y_trend, z_trend, '-', 'Color', node_colors(ni,:), 'LineWidth', 2, ...
            'HandleVisibility', 'off');
        scatter(y_trend, z_trend, 80, node_colors(ni,:), node_markers{ni}, 'filled', ...
            'DisplayName', sprintf('Node %d', node_ids(ni)));
        for si = 1:numel(scale_factors)
            text(y_trend(si), z_trend(si), sprintf('  %.2fx', scale_factors(si)), ...
                'FontSize', 7, 'Color', node_colors(ni,:));
        end
    end

    xlabel('y (mm)'); ylabel('z (mm)'); legend('Location','best');
    grid on; axis equal; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('endpoint_trend_yz_cables_%s.png', suffix)), 'Resolution', 300);

    %% Save sweep data to Excel
    T_trio = table(scale_factors', ...
        endpoint_y(1,:)', endpoint_z(1,:)', ...
        endpoint_y(2,:)', endpoint_z(2,:)', ...
        endpoint_y(3,:)', endpoint_z(3,:)', ...
        'VariableNames', {'ScaleFactor', ...
                          'Node12_y_mm','Node12_z_mm', ...
                          'Node13_y_mm','Node13_z_mm', ...
                          'Node14_y_mm','Node14_z_mm'});
    writetable(T_trio, fullfile(save_dir, sprintf('sweep_data_%s.xlsx', suffix)), ...
        'Sheet', sprintf('Cables%s_YZ', suffix));

    %% ------------------------------------------------------------------
    %% Sweep 2 - angle study
    %% ------------------------------------------------------------------

    colors_ang   = parula(numel(scale_factors_ang));
    centroid_y   = zeros(numel(scale_factors_ang), substep);
    centroid_z   = zeros(numel(scale_factors_ang), substep);
    theta_deg    = zeros(numel(scale_factors_ang), substep);
    final_cy     = zeros(1, numel(scale_factors_ang));
    final_cz     = zeros(1, numel(scale_factors_ang));
    final_theta  = zeros(1, numel(scale_factors_ang));
    final_cy_top = zeros(1, numel(scale_factors_ang));
    final_cz_top = zeros(1, numel(scale_factors_ang));
    init_cy      = zeros(1, numel(scale_factors_ang));
    init_cz      = zeros(1, numel(scale_factors_ang));
    init_cy_top  = zeros(1, numel(scale_factors_ang));
    init_cz_top  = zeros(1, numel(scale_factors_ang));

    for si = 1:numel(scale_factors_ang)

        q_i             = q;
        q_i(act_cables) = q(act_cables) * scale_factors_ang(si);
        t_i    = diag(l) * q_i;
        l0_i   = E .* A .* l ./ (t_i + E .* A);
        mass_i = rho .* A .* l0_i;

        [w_t_i, dnb_t_i, l0_t_i, Ia_i, Ib_i] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, ind_dl0, dl0, ...
            l0_i, b_rom, gravity, [0;0;-9.8], C, mass_i);

        data_i.N=N; data_i.C=C; data_i.ne=ne; data_i.nn=nn;
        data_i.Ia=Ia_i; data_i.Ib=Ib_i;
        data_i.E=E; data_i.A=A; data_i.l0=l0_i;
        data_i.index_b=index_b; data_i.index_s=index_s;
        data_i.consti_data=consti_data; data_i.material=material;
        data_i.w_t=w_t_i; data_i.dnb_t=dnb_t_i; data_i.l0_t=l0_t_i;
        data_i.substep=substep;
        data_out_i = static_solver2(data_i);

        n_t_i   = data_out_i.n_out;
        n_steps = size(n_t_i, 2);

        for step = 1:n_steps
            cy_bot = mean(n_t_i(3*bottom_nodes-1, step)) * 1000;
            cz_bot = mean(n_t_i(3*bottom_nodes,   step)) * 1000;
            cy_top = mean(n_t_i(3*top_nodes-1,    step)) * 1000;
            cz_top = mean(n_t_i(3*top_nodes,       step)) * 1000;
            dv_y   = cy_bot - cy_top;
            dv_z   = cz_bot - cz_top;
            theta_deg(si, step)  = atan2d(dv_y, -dv_z);
            centroid_y(si, step) = cy_bot;
            centroid_z(si, step) = cz_bot;

            if step == 1
                init_cy(si)     = cy_bot;
                init_cz(si)     = cz_bot;
                init_cy_top(si) = cy_top;
                init_cz_top(si) = cz_top;
            end
        end

        final_cy(si)     = centroid_y(si, n_steps);
        final_cz(si)     = centroid_z(si, n_steps);
        final_theta(si)  = theta_deg(si, n_steps);
        final_cy_top(si) = mean(n_t_i(3*top_nodes-1, n_steps)) * 1000;
        final_cz_top(si) = mean(n_t_i(3*top_nodes,   n_steps)) * 1000;

        if si == 1
            N_mech = reshape(n_t_i(:, 1), 3, nn);
        end

    end

    %% Plot - centroid line and angle evolution (final state only)
    figure; hold on;
    title(sprintf('Centroid line & tilt angle - %s: Cables %s sweep', ...
        D_cfg.label, num2str(act_cables')));

    ref_y     = mean(final_cy_top);
    z_ref_top = min(final_cz_top) - 20;
    z_ref_bot = max(final_cz)     + 20;
    plot([ref_y ref_y], [z_ref_top, z_ref_bot], 'k--', 'LineWidth', 1.2, ...
        'DisplayName', 'Vertical z-axis');

    for si = 1:numel(scale_factors_ang)
        cy_t = final_cy_top(si); cz_t = final_cz_top(si);
        cy_b = final_cy(si);     cz_b = final_cz(si);

        plot([cy_t cy_b], [cz_t cz_b], '-', 'Color', colors_ang(si,:), ...
            'LineWidth', 2, ...
            'DisplayName', sprintf('%.2fx  (%.1f°)', scale_factors_ang(si), final_theta(si)));
        plot(cy_t, cz_t, '^', 'Color', colors_ang(si,:), 'MarkerSize', 7, ...
            'MarkerFaceColor', colors_ang(si,:), 'HandleVisibility', 'off');
        plot(cy_b, cz_b, 'o', 'Color', colors_ang(si,:), 'MarkerSize', 7, ...
            'MarkerFaceColor', colors_ang(si,:), 'HandleVisibility', 'off');

        arc_r     = 15;
        ang_start = 270;
        ang_end   = 270 - final_theta(si);
        ang_range = linspace(deg2rad(ang_start), deg2rad(ang_end), 30);
        arc_y = cy_t + arc_r * cos(ang_range);
        arc_z = cz_t + arc_r * sin(ang_range);
        plot(arc_y, arc_z, '-', 'Color', colors_ang(si,:), 'LineWidth', 1, ...
            'HandleVisibility', 'off');
        mid_ang = deg2rad((ang_start + ang_end) / 2);
        text(cy_t + (arc_r+4)*cos(mid_ang), cz_t + (arc_r+4)*sin(mid_ang), ...
            sprintf('%.1f°', final_theta(si)), ...
            'FontSize', 7, 'Color', colors_ang(si,:), 'HorizontalAlignment', 'center');
    end

    xlabel('y (mm)'); ylabel('z (mm)'); legend('Location','best');
    axis equal; grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('centroid_line_angle_evolution_%s.png', suffix)), 'Resolution', 300);

    %% Plot - start and end centroid lines overlaid
    figure; hold on;
    title(sprintf('Start vs End centroid line - %s: Cables %s sweep', ...
        D_cfg.label, num2str(act_cables')));

    % Faded mechanism overlay (yz plane, scale 1.0x, step 1)
    for e = 1:size(C_b, 1)
        h_n  = find(C_b(e,:) ==  1);
        ti_n = find(C_b(e,:) == -1);
        hl = plot([N_mech(2,ti_n) N_mech(2,h_n)]*1000, ...
                [N_mech(3,ti_n) N_mech(3,h_n)]*1000, ...
                '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 2.0, 'HandleVisibility', 'off');
        hl.Color(4) = 0.15;
    end
    for e = 1:size(C_s, 1)
        h_n  = find(C_s(e,:) ==  1);
        ti_n = find(C_s(e,:) == -1);
        hl = plot([N_mech(2,ti_n) N_mech(2,h_n)]*1000, ...
                [N_mech(3,ti_n) N_mech(3,h_n)]*1000, ...
                '-', 'Color', [0.4 0.4 0.8], 'LineWidth', 1.0, 'HandleVisibility', 'off');
        hl.Color(4) = 0.15;
    end
    for nd = 1:nn
        hl = plot(N_mech(2,nd)*1000, N_mech(3,nd)*1000, '.', ...
                'Color', [0.4 0.4 0.4], 'MarkerSize', 12, 'HandleVisibility', 'off');
        hl.Color(4) = 0.20;
    end

    % Vertical reference
    all_y = [init_cy_top, init_cy, final_cy_top, final_cy];
    all_z = [init_cz_top, init_cz, final_cz_top, final_cz];
    z_ref_top = min(all_z) - 20;
    z_ref_bot = max(all_z) + 20;
    ref_y_mid = mean([init_cy_top, final_cy_top]);
    plot([ref_y_mid ref_y_mid], [z_ref_top, z_ref_bot], 'k--', 'LineWidth', 1.0, ...
        'HandleVisibility', 'off');

    for si = 1:numel(scale_factors_ang)
        clr        = colors_ang(si,:);
        init_angle = theta_deg(si, 1);
        end_angle  = final_theta(si);
        lbl        = sprintf('%.2fx:  %.1f° → %.1f°', scale_factors_ang(si), init_angle, end_angle);

        % Start line - dashed
        plot([init_cy_top(si) init_cy(si)], [init_cz_top(si) init_cz(si)], ...
            '--', 'Color', clr, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot(init_cy_top(si), init_cz_top(si), '^', 'Color', clr, ...
            'MarkerSize', 6, 'HandleVisibility', 'off');
        plot(init_cy(si), init_cz(si), 'o', 'Color', clr, ...
            'MarkerSize', 6, 'HandleVisibility', 'off');

        % End line - solid, carries the legend entry
        plot([final_cy_top(si) final_cy(si)], [final_cz_top(si) final_cz(si)], ...
            '-', 'Color', clr, 'LineWidth', 2.5, 'DisplayName', lbl);
        plot(final_cy_top(si), final_cz_top(si), '^', 'Color', clr, ...
            'MarkerSize', 7, 'MarkerFaceColor', clr, 'HandleVisibility', 'off');
        plot(final_cy(si), final_cz(si), 'o', 'Color', clr, ...
            'MarkerSize', 7, 'MarkerFaceColor', clr, 'HandleVisibility', 'off');
    end

    plot(nan, nan, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Start');
    plot(nan, nan, 'k-',  'LineWidth', 2.5, 'DisplayName', 'End');

    xlabel('y (mm)'); ylabel('z (mm)'); legend('Location', 'best');
    axis equal; grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('centroid_start_vs_end_%s.png', suffix)), 'Resolution', 300);



    %% Plot - centroid trajectory
    figure; hold on;
    title(sprintf('Centroid trajectory nodes 12-14 - %s: Cables %s sweep', ...
        D_cfg.label, num2str(act_cables')));
    for si = 1:numel(scale_factors_ang)
        y_path = centroid_y(si,:); z_path = centroid_z(si,:);
        dy = diff(y_path); dz = diff(z_path);
        quiver(y_path(1:end-1), z_path(1:end-1), dy, dz, 0, ...
            'Color', colors_ang(si,:), 'MaxHeadSize', 0.5, ...
            'DisplayName', sprintf('%.2fx', scale_factors_ang(si)));
        plot(y_path(1), z_path(1), 'o', 'Color', colors_ang(si,:), ...
            'MarkerSize', 6, 'HandleVisibility', 'off');
    end
    xlabel('y (mm)'); ylabel('z (mm)'); legend('Location','best'); grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('centroid_traj_yz_cables_%s.png', suffix)), 'Resolution', 300);

    %% Plot - angle vs load step
    figure; hold on;
    title(sprintf('Range of Motion - %s', ...
        D_cfg.label));
    for si = 1:numel(scale_factors_ang)
        plot(1:n_steps, theta_deg(si,:), '-o', 'Color', colors_ang(si,:), ...
            'LineWidth', 1.5, 'MarkerSize', 5, ...
            'DisplayName', sprintf('%.2fx', scale_factors_ang(si)));
    end
    xlabel('Load step'); ylabel('Angle from vertical (°)');
    legend('Location','best'); grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('angle_vs_loadstep_cables_%s.png', suffix)), 'Resolution', 300);


    %% Plot - angle vs actuation (mm) by pretension level
    x_act = linspace(0, abs(dl0(1)) * 1000, n_steps);  % 0 to 130 mm

    figure; hold on;
    title(sprintf('Range of Motion - %s', ...
        D_cfg.label));

    for si = 1:numel(scale_factors_ang)
        plot(x_act, theta_deg(si, :), '-o', ...
            'Color',      colors_ang(si, :), ...
            'LineWidth',  1.5, ...
            'MarkerSize', 5, ...
            'DisplayName', sprintf('%.2fx', scale_factors_ang(si)));
    end

    xlabel('Actuation (mm)');
    ylabel('Tilt angle from vertical (°)');
    legend('Location', 'best');
    grid on; hold off;

    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('angle_vs_actuation_mm_%s.png', suffix)), 'Resolution', 300);


    %% Plot - final angle vs scale factor
    figure;
    plot(scale_factors_ang, final_theta, '-o', 'Color', [0.1 0.3 0.85], ...
        'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', [0.1 0.3 0.85]);
    xlabel('Prestress scale factor');
    ylabel('Final tilt angle from vertical (deg)');
    title(sprintf('Final ROM angle vs prestress scale - %s: Cables %s', ...
        D_cfg.label, num2str(act_cables')));
    grid on;
    exportgraphics(gcf, fullfile(save_dir, ...
        sprintf('final_angle_vs_scale_cables_%s.png', suffix)), 'Resolution', 300);

    %% Save angle study to Excel
    substep_labels = arrayfun(@(s) sprintf('Step_%d', s), 1:n_steps, 'UniformOutput', false);
    row_names      = arrayfun(@(s) sprintf('Scale_%.2fx', s), scale_factors_ang, 'UniformOutput', false);

    T_cy  = array2table(centroid_y, 'VariableNames', substep_labels, 'RowNames', row_names);
    T_cz  = array2table(centroid_z, 'VariableNames', substep_labels, 'RowNames', row_names);
    T_th  = array2table(theta_deg,  'VariableNames', substep_labels, 'RowNames', row_names);
    T_sum = table(scale_factors_ang', final_cy', final_cz', final_theta', ...
        'VariableNames', {'ScaleFactor','FinalCentroid_y_mm','FinalCentroid_z_mm','FinalAngle_deg'});

    xl_file = fullfile(save_dir, sprintf('angle_study_data_%s.xlsx', suffix));
    writetable(T_cy,  xl_file, 'Sheet', 'Centroid_y_mm', 'WriteRowNames', true);
    writetable(T_cz,  xl_file, 'Sheet', 'Centroid_z_mm', 'WriteRowNames', true);
    writetable(T_th,  xl_file, 'Sheet', 'Angle_deg',     'WriteRowNames', true);
    writetable(T_sum, xl_file, 'Sheet', 'Summary');

    fprintf('%s direction complete. Data saved to %s\n', D_cfg.label, xl_file);

    
end % direction loop


%% =========================================================================
%% GEOMETRY SIZE SWEEP - tilt vs actuation at scale_factor = 1
%% =========================================================================
small_l_base      = 0.092*2;
long_l_base       = 0.200*2;
edge_radius_base  = 0.060*2;
delta_length_base = 0.01*2;

size_mults       = 0.25:0.25:2.0;
n_sm             = numel(size_mults);
x_act_sw         = linspace(0, 0.9, substep);
colors_sm        = parula(n_sm);
theta_sz         = zeros(n_sm, substep, 2);   % dim 3: 1=Fwd, 2=Bwd

for si = 1:n_sm
    sm = size_mults(si);
    fprintf('\n[GeomSweep] size %.2fx ...\n', sm);

    N_g = top_snelson(edge_radius_base*sm, long_l_base*sm);
    N_g = [N_g joint_bar_nodes(small_l_base*sm, N_g, delta_length_base*sm)];
    N_g = [N_g bottom_snelson(edge_radius_base*sm, long_l_base*sm, N_g, delta_length_base*sm)];

    C_b_g = tenseg_ind2C(C_b_in, N_g);
    C_s_g = tenseg_ind2C(C_s_in, N_g);
    C_g   = [C_b_g; C_s_g];
    [ne_g, nn_g] = size(C_g);

    Gp_g = tenseg_str_gp(gr, C_g);
    [Ia_pre_g, ~, ~, b_rom_g] = tenseg_boundary(pinned_X, pinned_Y, pinned_Z, nn_g);

    [~, A_1ag_g, ~, ~, l_g, ~] = tenseg_equilibrium_matrix1(N_g, C_g, Gp_g, Ia_pre_g);
    [~, ~, ~, V2_g, ~]          = tenseg_svd(A_1ag_g);

    n_modes_g = size(V2_g, 2);
    n_gp_g    = size(V2_g, 1);
    br_g = 1:n_bar_gp;
    sr_g = n_bar_gp+1 : n_gp_g-n_act_gp;
    ar_g = n_gp_g-n_act_gp+1 : n_gp_g;

    Alp_g = [ [-V2_g(sr_g,:),  ones(numel(sr_g),1)];
               [ V2_g(br_g,:),  ones(numel(br_g),1)];
               [ V2_g(ar_g,:),  zeros(numel(ar_g),1)];
               [-V2_g(ar_g,:),  zeros(numel(ar_g),1)] ];
    blp_g = [zeros(numel(sr_g)+numel(br_g),1);
             eps_act*ones(numel(ar_g),1);
             zeros(numel(ar_g),1)];
    lb_g  = [-ones(n_modes_g,1); 0];
    ub_g  = [ ones(n_modes_g,1); Inf];
    f_g   = [zeros(n_modes_g,1); -1];

    xopt_g = linprog(f_g, Alp_g, blp_g, [], [], lb_g, ub_g);
    if isempty(xopt_g)
        warning('[GeomSweep] size %.2fx: linprog failed, skipping.', sm);
        theta_sz(si,:,:) = NaN;
        continue;
    end

    z_g  = xopt_g(1:n_modes_g);
    z_g  = z_g / norm(z_g) * min_valid_scale;
    q_g  = Gp_g * (V2_g * z_g);
    t_g  = diag(l_g) * q_g;

    nb_g    = size(C_b_g, 1);
    A_e_g   = [A_bar*sm^2*ones(nb_g,1);   A_string*sm^2*ones(ne_g-nb_g,1)];
    E_e_g   = [Eb*ones(nb_g,1);      Es*ones(ne_g-nb_g,1)];
    rho_e_g = [rho_b*ones(nb_g,1);   rho_s*ones(ne_g-nb_g,1)];
    idx_b_g = 1:nb_g;
    idx_s_g = nb_g+1:ne_g;

    l0_g   = E_e_g .* A_e_g .* l_g ./ (t_g + E_e_g .* A_e_g);
    mass_g = rho_e_g .* A_e_g .* l0_g;

    for dir_idx = 1:2
        D_g   = directions(dir_idx);
        dl0_g = -0.9 * l0_g(D_g.ind_dl0);

        [w_t_g, dnb_t_g, l0_t_g, Ia_g, Ib_g] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, D_g.ind_dl0, dl0_g, ...
            l0_g, b_rom_g, gravity, [0;0;-9.8], C_g, mass_g);

        data_g.N=N_g; data_g.C=C_g; data_g.ne=ne_g; data_g.nn=nn_g;
        data_g.Ia=Ia_g; data_g.Ib=Ib_g;
        data_g.E=E_e_g; data_g.A=A_e_g; data_g.l0=l0_g;
        data_g.index_b=idx_b_g; data_g.index_s=idx_s_g;
        data_g.consti_data=consti_data; data_g.material=material;
        data_g.w_t=w_t_g; data_g.dnb_t=dnb_t_g; data_g.l0_t=l0_t_g;
        data_g.substep=substep;
        data_out_g = static_solver2(data_g);

        n_t_g = data_out_g.n_out;
        for step = 1:size(n_t_g,2)
            cy_b = mean(n_t_g(3*bottom_nodes-1, step)) * 1000;
            cz_b = mean(n_t_g(3*bottom_nodes,   step)) * 1000;
            cy_t = mean(n_t_g(3*top_nodes-1,    step)) * 1000;
            cz_t = mean(n_t_g(3*top_nodes,       step)) * 1000;
            theta_sz(si, step, dir_idx) = atan2d(cy_b - cy_t, -(cz_b - cz_t));
        end
    end
end
%% sdf
figure; hold on;
title('Range of Motion - Forward: Geometry Size Sweep');
for si = 1:n_sm
    plot(x_act_sw, theta_sz(si,:,1), '-o', 'Color', colors_sm(si,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, ...
        'DisplayName', sprintf('%.2fx size', size_mults(si)));
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'geom_sweep_forward.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Geometry Size Sweep');
for si = 1:n_sm
    plot(x_act_sw, theta_sz(si,:,2), '-o', 'Color', colors_sm(si,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, ...
        'DisplayName', sprintf('%.2fx size', size_mults(si)));
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'geom_sweep_backward.png'), 'Resolution', 300);

%% =========================================================================
%% PRESTRESS SCALE SWEEP - tilt vs actuation at scale_factor = 1
%% =========================================================================
scale_mults = 0.25:0.25:2.0;
n_scp       = numel(scale_mults);
colors_scp  = parula(n_scp);
theta_sc    = zeros(n_scp, substep, 2);

% z after main script = z_normalized * min_valid_scale; recover z_norm:
z_norm = z / min_valid_scale;

for si = 1:n_scp
    sc = scale_mults(si);
    fprintf('\n[ScaleSweep] scale %.2fx ...\n', sc);

    z_p    = z_norm * sc * min_valid_scale;
    q_p    = Gp * (V2 * z_p);
    t_p    = diag(l) * q_p;
    l0_p   = E .* A .* l ./ (t_p + E .* A);
    mass_p = rho .* A .* l0_p;

    for dir_idx = 1:2
        D_p   = directions(dir_idx);
        dl0_p = -0.9 * l0_p(D_p.ind_dl0);

        [w_t_p, dnb_t_p, l0_t_p, Ia_p, Ib_p] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, D_p.ind_dl0, dl0_p, ...
            l0_p, b_rom, gravity, [0;0;-9.8], C, mass_p);

        data_p.N=N; data_p.C=C; data_p.ne=ne; data_p.nn=nn;
        data_p.Ia=Ia_p; data_p.Ib=Ib_p;
        data_p.E=E; data_p.A=A; data_p.l0=l0_p;
        data_p.index_b=index_b; data_p.index_s=index_s;
        data_p.consti_data=consti_data; data_p.material=material;
        data_p.w_t=w_t_p; data_p.dnb_t=dnb_t_p; data_p.l0_t=l0_t_p;
        data_p.substep=substep;
        data_out_p = static_solver2(data_p);

        n_t_p = data_out_p.n_out;
        for step = 1:size(n_t_p,2)
            cy_b = mean(n_t_p(3*bottom_nodes-1, step)) * 1000;
            cz_b = mean(n_t_p(3*bottom_nodes,   step)) * 1000;
            cy_t = mean(n_t_p(3*top_nodes-1,    step)) * 1000;
            cz_t = mean(n_t_p(3*top_nodes,       step)) * 1000;
            theta_sc(si, step, dir_idx) = atan2d(cy_b - cy_t, -(cz_b - cz_t));
        end
    end
end

figure; hold on;
title('Range of Motion - Forward: Prestress Scale Sweep');
for si = 1:n_scp
    plot(x_act_sw, theta_sc(si,:,1), '-o', 'Color', colors_scp(si,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, ...
        'DisplayName', sprintf('%.2fx Initial Pretension', scale_mults(si)));
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'scale_sweep_forward.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Prestress Scale Sweep');
for si = 1:n_scp
    plot(x_act_sw, theta_sc(si,:,2), '-o', 'Color', colors_scp(si,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, ...
        'DisplayName', sprintf('%.2fx Initial Pretension', scale_mults(si)));
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'scale_sweep_backward.png'), 'Resolution', 300);

%% =========================================================================
%% COMBINED SIZE × PRESTRESS SWEEP - tilt vs actuation
%%   Outer loop: 8 size multipliers (0.25x–2.00x)
%%   Inner loop: 8 prestress multipliers (0.25x–2.00x)
%%   All prestress lines for a given size share one colour.
%% =========================================================================
size_mults_c  = 0.5:0.25:2.0;
scale_mults_c = 0.25:0.25:2.0;
n_sm_c        = numel(size_mults_c);
n_sc_c        = numel(scale_mults_c);
x_act_comb    = linspace(0, 0.9, substep);
colors_sz_c   = parula(n_sm_c);

theta_comb   = zeros(n_sm_c, n_sc_c, substep, 2);
q_gp_rows    = {};   % accumulates {sm, sc, q_cp(1), q_cp(2), ...} per run

for si = 1:n_sm_c
    sm = size_mults_c(si);
    fprintf('\n[CombSweep] size %.2fx ...\n', sm);

    N_c = top_snelson(edge_radius_base*sm, long_l_base*sm);
    N_c = [N_c joint_bar_nodes(small_l_base*sm, N_c, delta_length_base*sm)];
    N_c = [N_c bottom_snelson(edge_radius_base*sm, long_l_base*sm, N_c, delta_length_base*sm)];

    C_b_c = tenseg_ind2C(C_b_in, N_c);
    C_s_c = tenseg_ind2C(C_s_in, N_c);
    C_c   = [C_b_c; C_s_c];
    [ne_c, nn_c] = size(C_c);

    Gp_c = tenseg_str_gp(gr, C_c);
    [Ia_pre_c, ~, ~, b_rom_c] = tenseg_boundary(pinned_X, pinned_Y, pinned_Z, nn_c);

    [~, A_1ag_c, ~, ~, l_c, ~] = tenseg_equilibrium_matrix1(N_c, C_c, Gp_c, Ia_pre_c);
    [~, ~, ~, V2_c, ~]          = tenseg_svd(A_1ag_c);

    n_modes_c = size(V2_c, 2);
    n_gp_c    = size(V2_c, 1);
    br_c = 1:n_bar_gp;
    sr_c = n_bar_gp+1 : n_gp_c-n_act_gp;
    ar_c = n_gp_c-n_act_gp+1 : n_gp_c;

    Alp_c = [ [-V2_c(sr_c,:),  ones(numel(sr_c),1)];
               [ V2_c(br_c,:),  ones(numel(br_c),1)];
               [ V2_c(ar_c,:),  zeros(numel(ar_c),1)];
               [-V2_c(ar_c,:),  zeros(numel(ar_c),1)] ];
    blp_c = [zeros(numel(sr_c)+numel(br_c),1);
             eps_act*ones(numel(ar_c),1);
             zeros(numel(ar_c),1)];
    lb_c  = [-ones(n_modes_c,1); 0];
    ub_c  = [ ones(n_modes_c,1); Inf];
    f_c   = [zeros(n_modes_c,1); -1];

    xopt_c = linprog(f_c, Alp_c, blp_c, [], [], lb_c, ub_c);
    if isempty(xopt_c)
        warning('[CombSweep] size %.2fx: linprog failed, skipping.', sm);
        theta_comb(si,:,:,:) = NaN;
        continue;
    end

    z_c_norm = xopt_c(1:n_modes_c);
    z_c_norm = z_c_norm / norm(z_c_norm);

    nb_c    = size(C_b_c, 1);
    A_e_c   = [A_bar*sm^2*ones(nb_c,1);   A_string*sm^2*ones(ne_c-nb_c,1)];
    E_e_c   = [Eb*ones(nb_c,1);      Es*ones(ne_c-nb_c,1)];
    rho_e_c = [rho_b*ones(nb_c,1);   rho_s*ones(ne_c-nb_c,1)];
    idx_b_c = 1:nb_c;
    idx_s_c = nb_c+1:ne_c;

    for pi = 1:n_sc_c
        sc = scale_mults_c(pi);
        z_cp    = z_c_norm * sc * min_valid_scale;
        q_cp    = Gp_c * (V2_c * z_cp);
        q_gp_rows(end+1, :) = [{sm, sc}, num2cell(q_cp')];
        t_cp    = diag(l_c) * q_cp;
        l0_cp   = E_e_c .* A_e_c .* l_c ./ (t_cp + E_e_c .* A_e_c);
        mass_cp = rho_e_c .* A_e_c .* l0_cp;

        for dir_idx = 1:2
            D_cp   = directions(dir_idx);
            dl0_cp = -0.9 * l0_cp(D_cp.ind_dl0);

            [w_t_cp, dnb_t_cp, l0_t_cp, Ia_cp, Ib_cp] = tenseg_load_prestress( ...
                substep, ind_w, w, ind_dnb, dnb0, D_cp.ind_dl0, dl0_cp, ...
                l0_cp, b_rom_c, gravity, [0;0;-9.8], C_c, mass_cp);

            data_cp.N=N_c; data_cp.C=C_c; data_cp.ne=ne_c; data_cp.nn=nn_c;
            data_cp.Ia=Ia_cp; data_cp.Ib=Ib_cp;
            data_cp.E=E_e_c; data_cp.A=A_e_c; data_cp.l0=l0_cp;
            data_cp.index_b=idx_b_c; data_cp.index_s=idx_s_c;
            data_cp.consti_data=consti_data; data_cp.material=material;
            data_cp.w_t=w_t_cp; data_cp.dnb_t=dnb_t_cp; data_cp.l0_t=l0_t_cp;
            data_cp.substep=substep;
            data_out_cp = static_solver2(data_cp);

            n_t_cp = data_out_cp.n_out;
            for step = 1:size(n_t_cp,2)
                cy_b = mean(n_t_cp(3*bottom_nodes-1, step)) * 1000;
                cz_b = mean(n_t_cp(3*bottom_nodes,   step)) * 1000;
                cy_t = mean(n_t_cp(3*top_nodes-1,    step)) * 1000;
                cz_t = mean(n_t_cp(3*top_nodes,       step)) * 1000;
                theta_comb(si, pi, step, dir_idx) = atan2d(cy_b - cy_t, -(cz_b - cz_t));
            end
        end
    end
end

n_qgp   = size(q_gp_rows, 2) - 2;
header  = [{'Size Scale', 'Pretension Scale'}, ...
           arrayfun(@(k) sprintf('q_gp_%d', k), 1:n_qgp, 'UniformOutput', false)];
writecell([header; q_gp_rows], fullfile(save_dir, 'combined_sweep_q_gp.xlsx'));

figure; hold on;
title('Range of Motion - Forward: Size \times Prestress Combined Sweep (all lines)');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        plot(x_act_comb, squeeze(theta_comb(si,pi,:,1))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_forward_all.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Size \times Prestress Combined Sweep (all lines)');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        plot(x_act_comb, squeeze(theta_comb(si,pi,:,2))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_backward_all.png'), 'Resolution', 300);

base_sc_idx = find(abs(scale_mults_c - 1.0) < 1e-9, 1);

figure; hold on;
title('Range of Motion - Forward: Size \times Prestress Combined Sweep');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        is_base = (pi == base_sc_idx);
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        h = plot(x_act_comb, squeeze(theta_comb(si,pi,:,1))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
        if ~is_base
            h.Color(4) = 0.1;
            h.MarkerFaceColor = clr;
            drawnow;
            h.MarkerHandle.FaceColorData = uint8(255 * [clr, 0.1]');
            h.MarkerHandle.EdgeColorData = uint8(255 * [clr, 0.1]');
        end
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_forward.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Size \times Prestress Combined Sweep');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        is_base = (pi == base_sc_idx);
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        h = plot(x_act_comb, squeeze(theta_comb(si,pi,:,2))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
        if ~is_base
            h.Color(4) = 0.1;
            h.MarkerFaceColor = clr;
            drawnow;
            h.MarkerHandle.FaceColorData = uint8(255 * [clr, 0.1]');
            h.MarkerHandle.EdgeColorData = uint8(255 * [clr, 0.1]');
        end
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_backward.png'), 'Resolution', 300);

low_sc_idx = find(abs(scale_mults_c - 0.25) < 1e-9, 1);

figure; hold on;
title('Range of Motion - Forward: Combined Sweep (0.25x pten highlighted)');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        is_base = (pi == low_sc_idx);
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        h = plot(x_act_comb, squeeze(theta_comb(si,pi,:,1))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
        if ~is_base
            h.Color(4) = 0.1;
            h.MarkerFaceColor = clr;
            drawnow;
            h.MarkerHandle.FaceColorData = uint8(255 * [clr, 0.1]');
            h.MarkerHandle.EdgeColorData = uint8(255 * [clr, 0.1]');
        end
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_forward_low_pten.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Combined Sweep (0.25x pten highlighted)');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        is_base = (pi == low_sc_idx);
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        h = plot(x_act_comb, squeeze(theta_comb(si,pi,:,2))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
        if ~is_base
            h.Color(4) = 0.1;
            h.MarkerFaceColor = clr;
            drawnow;
            h.MarkerHandle.FaceColorData = uint8(255 * [clr, 0.1]');
            h.MarkerHandle.EdgeColorData = uint8(255 * [clr, 0.1]');
        end
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_backward_low_pten.png'), 'Resolution', 300);

high_sc_idx = find(abs(scale_mults_c - 2.0) < 1e-9, 1);

figure; hold on;
title('Range of Motion - Forward: Combined Sweep (2x pten highlighted)');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        is_base = (pi == high_sc_idx);
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        h = plot(x_act_comb, squeeze(theta_comb(si,pi,:,1))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
        if ~is_base
            h.Color(4) = 0.1;
            h.MarkerFaceColor = clr;
            drawnow;
            h.MarkerHandle.FaceColorData = uint8(255 * [clr, 0.1]');
            h.MarkerHandle.EdgeColorData = uint8(255 * [clr, 0.1]');
        end
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_forward_high_pten.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Combined Sweep (2x pten highlighted)');
for si = 1:n_sm_c
    clr = colors_sz_c(si,:);
    for pi = 1:n_sc_c
        is_base = (pi == high_sc_idx);
        hvis = 'off'; if pi == 1; hvis = 'on'; end
        h = plot(x_act_comb, squeeze(theta_comb(si,pi,:,2))', '-o', ...
            'Color', clr, 'LineWidth', 1.2, 'MarkerSize', 3, ...
            'MarkerFaceColor', clr, ...
            'DisplayName', sprintf('%.2fx size', size_mults_c(si)), ...
            'HandleVisibility', hvis);
        if ~is_base
            h.Color(4) = 0.1;
            h.MarkerFaceColor = clr;
            drawnow;
            h.MarkerHandle.FaceColorData = uint8(255 * [clr, 0.1]');
            h.MarkerHandle.EdgeColorData = uint8(255 * [clr, 0.1]');
        end
    end
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'combined_sweep_backward_high_pten.png'), 'Resolution', 300);

colors_sc_c = parula(n_sc_c);
for si = 1:n_sm_c
    sm_label = sprintf('%.2fx', size_mults_c(si));
    sm_tag   = strrep(sm_label, '.', 'p');

    figure; hold on;
    title(sprintf('Forward: Combined Sweep - Size %s (8 prestress scales)', sm_label));
    for pi = 1:n_sc_c
        plot(x_act_comb, squeeze(theta_comb(si,pi,:,1))', '-o', ...
            'Color', colors_sc_c(pi,:), 'LineWidth', 1.5, 'MarkerSize', 4, ...
            'DisplayName', sprintf('%.2fx pten', scale_mults_c(pi)));
    end
    xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
    legend('Location','best'); grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, sprintf('combined_persize_%s_forward.png', sm_tag)), 'Resolution', 300);

    figure; hold on;
    title(sprintf('Backward: Combined Sweep - Size %s (8 prestress scales)', sm_label));
    for pi = 1:n_sc_c
        plot(x_act_comb, squeeze(theta_comb(si,pi,:,2))', '-o', ...
            'Color', colors_sc_c(pi,:), 'LineWidth', 1.5, 'MarkerSize', 4, ...
            'DisplayName', sprintf('%.2fx pten', scale_mults_c(pi)));
    end
    xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
    legend('Location','best'); grid on; hold off;
    exportgraphics(gcf, fullfile(save_dir, sprintf('combined_persize_%s_backward.png', sm_tag)), 'Resolution', 300);
end

%% =========================================================================
%% WIDE PRETENSION SWEEP AT 1x SIZE - tilt vs actuation
%%   Fixed geometry: 1.0x
%%   Pretension scales: [1e-1, 1e0, ..., 1e5]  (7 decades)
%% =========================================================================
sm_wp          = 1.0;
pten_scales_wp = [1e-1, 1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7];
n_wp           = numel(pten_scales_wp);
x_act_wp       = linspace(0, 0.9, substep);
colors_wp      = parula(n_wp);
theta_wp       = zeros(n_wp, substep, 2);

fprintf('\n[WidePtenSweep] Building 1x geometry...\n');
N_wp = top_snelson(edge_radius_base*sm_wp, long_l_base*sm_wp);
N_wp = [N_wp joint_bar_nodes(small_l_base*sm_wp, N_wp, delta_length_base*sm_wp)];
N_wp = [N_wp bottom_snelson(edge_radius_base*sm_wp, long_l_base*sm_wp, N_wp, delta_length_base*sm_wp)];

C_b_wp = tenseg_ind2C(C_b_in, N_wp);
C_s_wp = tenseg_ind2C(C_s_in, N_wp);
C_wp   = [C_b_wp; C_s_wp];
[ne_wp, nn_wp] = size(C_wp);

Gp_wp = tenseg_str_gp(gr, C_wp);
[Ia_pre_wp, ~, ~, b_rom_wp] = tenseg_boundary(pinned_X, pinned_Y, pinned_Z, nn_wp);

[~, A_1ag_wp, ~, ~, l_wp, ~] = tenseg_equilibrium_matrix1(N_wp, C_wp, Gp_wp, Ia_pre_wp);
[~, ~, ~, V2_wp, ~]           = tenseg_svd(A_1ag_wp);

n_modes_wp = size(V2_wp, 2);
n_gp_wp    = size(V2_wp, 1);
br_wp = 1:n_bar_gp;
sr_wp = n_bar_gp+1 : n_gp_wp-n_act_gp;
ar_wp = n_gp_wp-n_act_gp+1 : n_gp_wp;

Alp_wp = [ [-V2_wp(sr_wp,:),  ones(numel(sr_wp),1)];
            [ V2_wp(br_wp,:),  ones(numel(br_wp),1)];
            [ V2_wp(ar_wp,:),  zeros(numel(ar_wp),1)];
            [-V2_wp(ar_wp,:),  zeros(numel(ar_wp),1)] ];
blp_wp = [zeros(numel(sr_wp)+numel(br_wp),1);
          eps_act*ones(numel(ar_wp),1);
          zeros(numel(ar_wp),1)];
lb_wp  = [-ones(n_modes_wp,1); 0];
ub_wp  = [ ones(n_modes_wp,1); Inf];
f_wp   = [zeros(n_modes_wp,1); -1];

xopt_wp = linprog(f_wp, Alp_wp, blp_wp, [], [], lb_wp, ub_wp);
if isempty(xopt_wp)
    error('[WidePtenSweep] linprog failed for 1x geometry.');
end
z_wp_norm = xopt_wp(1:n_modes_wp);
z_wp_norm = z_wp_norm / norm(z_wp_norm);

nb_wp    = size(C_b_wp, 1);
A_e_wp   = [A_bar*sm_wp^2*ones(nb_wp,1);   A_string*sm_wp^2*ones(ne_wp-nb_wp,1)];
E_e_wp   = [Eb*ones(nb_wp,1);              Es*ones(ne_wp-nb_wp,1)];
rho_e_wp = [rho_b*ones(nb_wp,1);           rho_s*ones(ne_wp-nb_wp,1)];
idx_b_wp = 1:nb_wp;
idx_s_wp = nb_wp+1:ne_wp;

for pi = 1:n_wp
    sc = pten_scales_wp(pi);
    fprintf('\n[WidePtenSweep] pretension scale %.4g ...\n', sc);

    z_wp    = z_wp_norm * sc * min_valid_scale;
    q_wp    = Gp_wp * (V2_wp * z_wp);
    t_wp    = diag(l_wp) * q_wp;
    l0_wp   = E_e_wp .* A_e_wp .* l_wp ./ (t_wp + E_e_wp .* A_e_wp);
    mass_wp = rho_e_wp .* A_e_wp .* l0_wp;

    for dir_idx = 1:2
        D_wp   = directions(dir_idx);
        dl0_wp = -0.9 * l0_wp(D_wp.ind_dl0);

        [w_t_wp, dnb_t_wp, l0_t_wp, Ia_wp, Ib_wp] = tenseg_load_prestress( ...
            substep, ind_w, w, ind_dnb, dnb0, D_wp.ind_dl0, dl0_wp, ...
            l0_wp, b_rom_wp, gravity, [0;0;-9.8], C_wp, mass_wp);

        data_wp.N=N_wp; data_wp.C=C_wp; data_wp.ne=ne_wp; data_wp.nn=nn_wp;
        data_wp.Ia=Ia_wp; data_wp.Ib=Ib_wp;
        data_wp.E=E_e_wp; data_wp.A=A_e_wp; data_wp.l0=l0_wp;
        data_wp.index_b=idx_b_wp; data_wp.index_s=idx_s_wp;
        data_wp.consti_data=consti_data; data_wp.material=material;
        data_wp.w_t=w_t_wp; data_wp.dnb_t=dnb_t_wp; data_wp.l0_t=l0_t_wp;
        data_wp.substep=substep;
        data_out_wp = static_solver2(data_wp);

        n_t_wp = data_out_wp.n_out;

        vid_name = fullfile(save_dir, sprintf('wide_pten_1x_pten%.4g_%s', sc, D_wp.label));
        global iiii; iiii = [];
        global time;  time = [];
        tenseg_video_slack(n_t_wp, C_b_wp, C_s_wp, l0_t_wp, idx_s_wp, [], [90,0], [], ...
            min(substep,50), vid_name, 1, material{2});

        for step = 1:size(n_t_wp, 2)
            cy_b = mean(n_t_wp(3*bottom_nodes-1, step)) * 1000;
            cz_b = mean(n_t_wp(3*bottom_nodes,   step)) * 1000;
            cy_t = mean(n_t_wp(3*top_nodes-1,    step)) * 1000;
            cz_t = mean(n_t_wp(3*top_nodes,       step)) * 1000;
            theta_wp(pi, step, dir_idx) = atan2d(cy_b - cy_t, -(cz_b - cz_t));
        end
    end
end

figure; hold on;
title('Range of Motion - Forward: Wide Pretension Sweep at 1x Size');
for pi = 1:n_wp
    plot(x_act_wp, theta_wp(pi,:,1), '-o', 'Color', colors_wp(pi,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, ...
        'DisplayName', sprintf('%.4gx Initial Pretension', pten_scales_wp(pi)));
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'wide_pten_sweep_1x_forward.png'), 'Resolution', 300);

figure; hold on;
title('Range of Motion - Backward: Wide Pretension Sweep at 1x Size');
for pi = 1:n_wp
    plot(x_act_wp, theta_wp(pi,:,2), '-o', 'Color', colors_wp(pi,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, ...
        'DisplayName', sprintf('%.4gx Initial Pretetnsion', pten_scales_wp(pi)));
end
xlabel('Actuation (fraction of rest length)'); ylabel('Tilt angle from vertical (°)');
legend('Location','best'); grid on; hold off;
exportgraphics(gcf, fullfile(save_dir, 'wide_pten_sweep_1x_backward.png'), 'Resolution', 300);
