clear all
close all
clc

%% Load Robot Model from URDF
robot = importrobot('../00001_PRR_zzy.urdf');
robot.DataFormat = 'row';

showdetails(robot);
show(robot);
fig = gcf;
fig.Theme = "light"; % Set to have light background


eeName   = robot.BodyNames{end}; % End-effector frame name ('ee')
baseName = robot.BaseName;        % Base frame name ('base_link')

% Fixed link structural dimensions [m] from URDF geometry
a1 = 0.50; % Length of link 1 (prismatic travel offset)
a2 = 0.40; % Offset of link 2 along x-axis
a3 = 0.40; % Length of link 3 along z-axis to the end-effector
linkParams = [a1 a2 a3];

g = -9.81 * [0 0 1]; % Gravity vector

%% DH Parameter Symbols (Standard Definition)
syms d theta a alpha real

function A = dhTransform(d, theta, a, alpha)
    % General Homogeneous Transformation Matrix (Denavit-Hartenberg)
    % Standard DH transformation from frame i-1 to frame i
    A = [cos(theta), -sin(theta)*cos(alpha),  sin(theta)*sin(alpha), a*cos(theta);
        sin(theta),  cos(theta)*cos(alpha), -cos(theta)*sin(alpha), a*sin(theta);
        0,           sin(alpha),             cos(alpha),            d;
        0,           0,                      0,                     1];
end

%% Define Joint Variables and Kinematic Parameters
% Joint 1: Prismatic along z0 (variable d1 = q1)
% Joint 2: Revolute about z1  (variable theta2 = q2)
% Joint 3: Revolute about z2  (variable theta3 = q3)
syms q1 q2 q3 real

q_sym = [q1 q2 q3];

% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
%                                                                         %
% Denavit-Hartenberg Table: [ d | theta | a | alpha ]                     %
%                                                                         %
% % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
DH_table = [q1   0    0     0;
            0    q2   a2  -pi/2;
            0    q3   0    pi/2];

%% Direct Kinematics

function [Tbe, pe, Rbe, frames] = computeDirectKinematics(q, linkParams)
    % Direct kinematics for the PRR (zzy) manipulator.
    %
    % Inputs:
    %   q          - 1x3 or 3x1 joint vector [q1, q2, q3] (symbolic or numeric)
    %                  q1 : prismatic displacement along z0 [m]
    %                  q2 : revolute angle about z1 [rad]
    %                  q3 : revolute angle about z2 [rad]
    %   linkParams - 1x3 vector of fixed URDF dimensions [a1, a2, a3] [m]
    %
    % Outputs:
    %   Tbe    - 4x4 homogeneous transformation matrix (base_link -> ee)
    %   pe     - 3x1 end-effector position vector [px; py; pz] [m]
    %   Rbe    - 3x3 end-effector rotation matrix
    %   frames - Struct containing intermediate transforms (Ab0, A01, A12, A23, A3e, Ab1, Ab2)
    
    q1 = q(1);
    q2 = q(2);
    q3 = q(3);
    
    a1 = linkParams(1); % Link 1 prismatic travel offset [m]
    a2 = linkParams(2); % Link 2 x-axis offset [m]
    a3 = linkParams(3); % Link 3 z-axis length to end-effector [m]
    
    % Standard Denavit-Hartenberg Table: [d, theta, a, alpha]
    DH = [q1,  0,   0,   0;
        0,   q2,  a2, -pi/2;
        0,   q3,  0,   pi/2];
    
    % Consecutive DH frame transformations
    A01 = dhTransform(DH(1,1), DH(1,2), DH(1,3), DH(1,4));
    A12 = dhTransform(DH(2,1), DH(2,2), DH(2,3), DH(2,4));
    A23 = dhTransform(DH(3,1), DH(3,2), DH(3,3), DH(3,4));
    
    % Base offset (base_link -> frame 0): 0.15 m pedestal + a1 housing offset
    Ab0 = [1, 0, 0, 0;
        0, 1, 0, 0;
        0, 0, 1, 0.15 + a1;
        0, 0, 0, 1];
    
    % Tool offset (frame 3 -> ee): a3 along z3
    A3e = [1, 0, 0, 0;
        0, 1, 0, 0;
        0, 0, 1, a3;
        0, 0, 0, 1];
    
    % Forward kinematics chain
    Ab1 = Ab0 * A01;
    Ab2 = Ab1 * A12;
    T03 = A01 * A12 * A23;
    Tbe = Ab0 * T03 * A3e;
    
    % Simplify only when inputs are symbolic
    if isa(Tbe, 'sym')
        Tbe = simplify(Tbe);
        Ab1 = simplify(Ab1);
        Ab2 = simplify(Ab2);
    end
    
    pe  = Tbe(1:3, 4);
    Rbe = Tbe(1:3, 1:3);
    
    % Export intermediate frames for Jacobian computation
    frames.Ab0 = Ab0;
    frames.A01 = A01;
    frames.A12 = A12;
    frames.A23 = A23;
    frames.A3e = A3e;
    frames.Ab1 = Ab1;
    frames.Ab2 = Ab2;
end

% Symbolic Direct Kinematics
[Tbe, pe, Rbe, frames] = computeDirectKinematics(q_sym, linkParams);

% Numeric Direct Kinematics
q_check  = [-0.20, 0.40, 0.60];
T_num = double(subs(Tbe, q_sym, q_check));

fprintf('End-effector Homogeneous Transformation Matrix Tbe(q):\n');
disp(Tbe);

fprintf('End-effector Position Vector pe(q):\n');
disp(pe);

% 2. Direct Kinematics - Comparison with Built-In Function

% Built-in FK from MATLAB Robotics System Toolbox
T_builtin = getTransform(robot, q_check, eeName, baseName);

% Matrix and pose discrepancies
T_error        = T_num - T_builtin;
max_error      = max(abs(T_error(:)));

tol = 1e-9;
if max_error < tol
    fprintf('Direct Kinematics: OK\n');
else
    fprintf('Direct Kinematics: ERROR\n');
end


%% Inverse Kinematics

function [q_branch1, q_branch2] = computeInverseKinematics(linkParams, p_sym)
    % computeInverseKinematic  Symbolic analytical inverse kinematics for the PRR manipulator (lab_01)
    %
    % Computes the joint configuration that places the end-effector at the desired
    % position [px_d; py_d; pz_d] in the base frame. Both analytical branches are
    % returned (elbow-up and elbow-down), exactly as derived in
    % lab_01/assignment_01.m.
    %
    % Works with symbolic inputs so you can substitute real values afterwards:
    %     syms px py pz real
    %     [qb1, qb2] = computeInverseKinematic(px, py, pz);
    %     qb1_num = double(subs(qb1, [px py pz], [0.45 0.20 0.80]));
    %
    % Inputs:
    %   px_d, py_d, pz_d - Desired end-effector position in base frame  [m]
    %                      (symbolic or numeric)
    %
    % Outputs:
    %   q_branch1 - 3x1 joint vector [q1; q2; q3] for Branch 1 (Elbow Up)  [m/rad]
    %   q_branch2 - 3x1 joint vector [q1; q2; q3] for Branch 2 (Elbow Down) [m/rad]
    %
    % Notes:
    %   - q2 = atan2(py_d, px_d) is common to both branches.
    %   - q3 has two solutions from asin((r - a2)/a3).
    %   - q1 = pz_d - a3*cos(q3) - 0.65 compensates for link-3 tilt and base offset.
    %
    % Example:
    %   syms px py pz real
    %   [qb1, qb2] = computeInverseKinematic(px, py, pz);
    a1 = linkParams(1); % Link 1 prismatic travel offset [m]
    a2 = linkParams(2); % Link 2 x-axis offset [m]
    a3 = linkParams(3); % Link 3 z-axis length to end-effector [m]
    
    base_z_offset = 0.15 + a1; % 0.65 m
    
    px = p_sym(1);
    py = p_sym(2);
    pz = p_sym(3);
    
    % Radial projection on the xy plane
    r = sqrt(px^2 + py^2);
    
    % Joint 2: rotation in the horizontal xy plane (common to both branches)
    q2 = atan2(py, px);
    
    % Joint 3: elevation angle - two trigonometric branches
    sin_q3 = (r - a2) / a3;
    
    q3_branch1 = asin(sin_q3);        % Branch 1 (Elbow Up)
    q3_branch2 = pi - asin(sin_q3);   % Branch 2 (Elbow Down)
    
    % Joint 1: prismatic vertical translation
    q1_branch1 = pz - a3*cos(q3_branch1) - base_z_offset;
    q1_branch2 = pz - a3*cos(q3_branch2) - base_z_offset;
    
    % Pack solutions as column vectors [q1; q2; q3]
    q_branch1 = [q1_branch1; q2; q3_branch1];
    q_branch2 = [q1_branch2; q2; q3_branch2];
end


fprintf('\n########### Inverse Kinematics - Manual ###########\n');

% Desired position variables in the base frame
syms px py pz real

p_sym = [px py pz];

[q_branch1, q_branch2] = computeInverseKinematics(linkParams, p_sym);

fprintf('Analytical Inverse Kinematics Solution - Branch 1:\n');
disp(q_branch1);

fprintf('Analytical Inverse Kinematics Solution - Branch 2:\n');
disp(q_branch2);


% Comparison with Built-In IK Solver

fprintf('\n########### Inverse Kinematics - Comparison ###########\n');

% Reachable target end-effector position
p_check = [0.45 0.20 0.80];

q_branch1_num = double(subs(q_branch1, p_sym, p_check));
q_branch2_num = double(subs(q_branch2, p_sym, p_check));

fprintf('Analytical IK q branch 1: [%.6f, %.6f, %.6f]\n', q_branch1_num);
fprintf('Analytical IK q branch 2: [%.6f, %.6f, %.6f]\n', q_branch2_num);

% Visualization of the Two IK Branches

figure('Name', 'Inverse Kinematics Branches', 'NumberTitle', 'off');

% Plot Branch 1 (Elbow Up)
ax1 = subplot(1, 2, 1);
show(robot, q_branch1_num', 'Frames', 'on', 'Parent', ax1);
hold(ax1, 'on');
scatter3(ax1, p_check(1), p_check(2), p_check(3), 100, 'ro', 'filled', 'MarkerEdgeColor', 'k');
grid(ax1, 'on');
axis(ax1, 'equal');
xlabel(ax1, 'X [m]'); ylabel(ax1, 'Y [m]'); zlabel(ax1, 'Z [m]');
title(ax1, 'Analytical IK - Branch 1 (Elbow Up)');
view(ax1, 3);

% Plot Branch 2 (Elbow Down)
ax2 = subplot(1, 2, 2);
show(robot, q_branch2_num', 'Frames', 'on', 'Parent', ax2);
hold(ax2, 'on');
scatter3(ax2, p_check(1), p_check(2), p_check(3), 100, 'ro', 'filled', 'MarkerEdgeColor', 'k');
grid(ax2, 'on');
axis(ax2, 'equal');
xlabel(ax2, 'X [m]'); ylabel(ax2, 'Y [m]'); zlabel(ax2, 'Z [m]');
title(ax2, 'Analytical IK - Branch 2 (Elbow Down)');
view(ax2, 3);

drawnow;

%% Geometric Jacobian [P R R] - Manual Symbolic Derivation

fprintf('\n########### Geometric Jacobian [P R R] - Manual ###########\n');

function [J_geo] = computeGeometricJacobian(frames, pe)
    % Symbolic geometric Jacobian [P R R]
    %
    % Computes the 6x3 geometric Jacobian mapping joint velocities to end-effector
    % spatial velocity, ordered as [J_p; J_o] (linear then angular).
    %
    % Inputs:
    %   frames - Intermediate frames
    %
    % Outputs:
    %   J_geo  - 6x3 symbolic geometric Jacobian [J_p; J_o]
    %   J_p - 3x3 symbolic linear-velocity part
    %   J_o - 3x3 symbolic angular-velocity part
    Ab0 = frames.Ab0;
    Ab1 = frames.Ab1;
    Ab2 = frames.Ab2;

    % Joint 1: Prismatic joint along z0
    z0 = Ab0(1:3, 3);
    p0 = Ab0(1:3, 4);
    
    % Joint 2: Revolute joint about z1
    z1  = Ab1(1:3, 3);
    p1  = Ab1(1:3, 4);
    
    % Joint 3: Revolute joint about z2
    z2  = Ab2(1:3, 3);
    p2  = Ab2(1:3, 4);
    
    % Columns of the linear velocity Jacobian J_p:
    % Joint 1 (Prismatic): joint1_p = z0
    % Joint 2 (Revolute):  joint2_p = z1 x (pe - p1)
    % Joint 3 (Revolute):  joint3_p = z2 x (pe - p2)
    joint1_p = z0;
    joint2_p = cross(z1, pe - p1);
    joint3_p = cross(z2, pe - p2);
    J_p = simplify([joint1_p, joint2_p, joint3_p]);
    
    % Columns of the angular velocity Jacobian J_o:
    % Joint 1 (Prismatic): joint1_o = [0; 0; 0]
    % Joint 2 (Revolute):  joint2_o = z1
    % Joint 3 (Revolute):  joint3_o = z2
    joint1_o = zeros(3, 1);
    joint2_o = z1;
    joint3_o = z2;
    J_o = simplify([joint1_o, joint2_o, joint3_o]);
    
    % Full Geometric Jacobian J_geo = [J_p; J_o]
    J_geo = [J_p; J_o];
end

[J_geo] = computeGeometricJacobian(frames, pe);


fprintf('Geometric Linear Jacobian J_p (3x3):\n');
disp(J_geo(1:3, 1:3));

fprintf('Geometric Angular Jacobian J_o (3x3):\n');
disp(J_geo(4:6, 1:3));

fprintf('Complete Geometric Jacobian J_geo (6x3):\n');
disp(J_geo);

%% Analytical Jacobian (ZYZ Euler Angles)

fprintf('\n########### Analytical Jacobian - Manual (ZYZ) ###########\n');

function [J_ana, euler_angles] = computeAnalyticalJacobian(q, Rbe, pe)
    % Symbolic analytical Jacobian (ZYZ Euler angles)
    %
    % Computes the 6x3 analytical Jacobian mapping joint velocities to
    % [linear end-effector velocity; ZYZ Euler angle rates].
    %
    % Inputs:
    %   q - 1x3 or 3x1 joint vector [q1, q2, q3] (symbolic or numeric)
    %     q1 : prismatic displacement along z0 [m]
    %     q2 : revolute angle about z1 [rad]
    %      q3 : revolute angle about z2 [rad]
    %   Rbe - 3x3 symbolic end-effector rotation matrix
    %   pe  - 3x1 symbolic end-effector position vector [px; py; pz]  [m]
    %
    % Outputs:
    %   J_ana - 6x3 symbolic analytical Jacobian [JAv; JAw]
    %   J_p - 3x3 symbolic translational part  d(pe)/dq
    %   J_o - 3x3 symbolic Euler-rate part     d([phi;theta;psi])/dq
    %   euler_angles - 3x1 symbolic ZYZ Euler angles [phi; theta; psi]
    %
    % ZYZ convention: R = Rz(phi) * Ry(theta) * Rz(psi), extracted from Rbe:
    %   phi   = atan2(Rbe(2,3), Rbe(1,3))
    %   theta = atan2(sqrt(Rbe(1,3)^2 + Rbe(2,3)^2), Rbe(3,3))
    %   psi   = atan2(Rbe(3,2), -Rbe(3,1))

    q1 = q(1);
    q2 = q(2);
    q3 = q(3);

    % Extract ZYZ Euler angles analytically from end-effector rotation matrix Rbe
    % R = Rz(phi) * Ry(theta) * Rz(psi)
    phi_euler   = atan2(Rbe(2,3), Rbe(1,3));
    theta_euler = atan2(sqrt(Rbe(1,3)^2 + Rbe(2,3)^2), Rbe(3,3));
    psi_euler   = atan2(Rbe(3,2), -Rbe(3,1));
    
    euler_angles = [phi_euler; theta_euler; psi_euler];
    
    % Translational Analytical Jacobian: J_p = d(pe)/dq
    J_p = jacobian(pe, [q1, q2, q3]);
    
    % Euler-angle-rate Analytical Jacobian: J_o = d(euler_angles)/dq
    J_o = jacobian(euler_angles, [q1, q2, q3]);
    
    % Complete Analytical Jacobian: J_ana = [J_p; J_o]
    J_ana = simplify([J_p; J_o]);
end

[J_ana, euler_angles] = computeAnalyticalJacobian(q_sym, Rbe, pe);

fprintf('ZYZ Euler Angles [phi; theta; psi]:\n');
disp(simplify(euler_angles));

fprintf('Translational Analytical Jacobian J_p (3x3):\n');
disp(simplify(J_ana(1:3, :)));

fprintf('Euler-Rate Analytical Jacobian J_o (3x3):\n');
disp(simplify(J_ana(4:6, :)));

fprintf('Euler-Rate Analytical Jacobian J_ana (3x3):\n');
disp(simplify(J_ana));
