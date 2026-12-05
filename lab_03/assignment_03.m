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
a_l1 = 0.50; % Length of link 1 (prismatic travel offset)
a_l2 = 0.40; % Offset of link 2 along x-axis
a_l3 = 0.40; % Length of link 3 along z-axis to the end-effector
linkParams = [a_l1 a_l2 a_l3];

% Fixed link weights [Kg] from URDF geometry
m_l1 = 1;
m_l2 = 1;
m_l3 = 1;
linkMasses = [m_l1 m_l2 m_l3];

% Gravity vector

syms g real
g0 = -1 * [0; 0; g]; % Column vector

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
DH_table = [q1   0    0      0;
            0    q2   a_l2  -pi/2;
            0    q3   0      pi/2];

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

% Z-axes, and rotation matrices in base frame
Ab0 = frames.Ab0;
Ab1 = frames.Ab1;
Ab2 = frames.Ab2;
Ab3 = frames.Ab2 * frames.A23;

z0 = Ab0(1:3, 3);  p0 = Ab0(1:3, 4);  Rb1 = Ab1(1:3, 1:3);
z1 = Ab1(1:3, 3);  p1 = Ab1(1:3, 4);  Rb2 = Ab2(1:3, 1:3);
z2 = Ab2(1:3, 3);  p2 = Ab2(1:3, 4);  Rb3 = Ab3(1:3, 1:3);

%% Kinetic Energy

syms I_l1_xx I_l1_yy I_l1_zz I_l1_xy I_l1_xz I_l1_yz real

I_l1 = [ I_l1_xx -I_l1_xy -I_l1_xz;
        -I_l1_xy  I_l1_yy -I_l1_yz;
        -I_l1_xz -I_l1_yz  I_l1_zz];

syms I_l2_xx I_l2_yy I_l2_zz I_l2_xy I_l2_xz I_l2_yz real

I_l2 = [ I_l2_xx -I_l2_xy -I_l2_xz;
        -I_l2_xy  I_l2_yy -I_l2_yz;
        -I_l2_xz -I_l2_yz  I_l2_zz];

syms I_l3_xx I_l3_yy I_l3_zz I_l3_xy I_l3_xz I_l3_yz real

I_l3 = [ I_l3_xx -I_l3_xy -I_l3_xz;
        -I_l3_xy  I_l3_yy -I_l3_yz;
        -I_l3_xz -I_l3_yz  I_l3_zz];

% Symbolic Center of Mass offsets along each link's local frame
syms lc1 lc2 lc3 real
% Link Center of Mass (CoM) positions in base frame
p_l1 = p1 + Rb1 * [0; 0; -lc1];
p_l2 = p2 + Rb2 * [-lc2; 0; 0];
p_l3 = p2 + Rb3 * [0; 0; lc3];

syms qd1 qd2 qd3 real
qd = [qd1; qd2; qd3];

syms pd_l1 pd_l2 pd_l3 real
pd = [pd_l1; pd_l2; pd_l3];

syms w_l1 w_l2 w_l3 real
w = [w_l1; w_l2; w_l3];

% Link 1
% To compute linear and angular velocity we use the Geometric Jacobian
% For Link 1 we take into consideration only the first column of J
J_p_l1 = [z0, zeros(3,1), zeros(3,1)];
J_o_l1 = zeros(3, 3);

% Link 2
% To compute linear and angular velocity we use the Geometric Jacobian
% For Link 2 we take into consideration the first 2 columns of J
J_p_l2 = [z0, cross(z1, p_l2 - p1), zeros(3,1)];
J_o_l2 = [zeros(3,1), z1, zeros(3,1)];

% Link 3
% To compute linear and angular velocity we use the Geometric Jacobian
% For Link 3 we take into consideration all the columns of J
J_p_l3 = [z0, cross(z1, p_l3 - p1), cross(z2, p_l3 - p2)];
J_o_l3 = [zeros(3,1), z1, z2];

% Manipulator Inertia Matrix B(q):
% T = 1/2 * dq^T * B(q) * dq
% B(q) = sum_i [ m_li * (J_P^li)^T * J_P^li + (J_O^li)^T * R_i * I_li^i * R_i^T * J_O^li ]
B1 = simplify(m_l1 * (J_p_l1.' * J_p_l1) + J_o_l1.' * (Rb1 * I_l1 * Rb1.') * J_o_l1);
B2 = simplify(m_l2 * (J_p_l2.' * J_p_l2) + J_o_l2.' * (Rb2 * I_l2 * Rb2.') * J_o_l2);
B3 = simplify(m_l3 * (J_p_l3.' * J_p_l3) + J_o_l3.' * (Rb3 * I_l3 * Rb3.') * J_o_l3);

B = simplify(B1 + B2 + B3);

fprintf("Inertia Matrix:\n");
disp(B);

%% Equations of Motion (Dynamic Model)

n = length(q_sym); % 3 DOF
q = q_sym;

% Coriolis and Centrifugal Matrix C(q, qd) [3x3] via Christoffel Symbols
C = sym(zeros(n, n));

for i = 1:n
    for j = 1:n
        C_ij = sym(0);
        for k = 1:n
            c_ijk = 1/2 * (diff(B(i, j), q(k)) + diff(B(i, k), q(j)) - diff(B(j, k), q(i)));
            C_ij = C_ij + c_ijk * qd(k);
        end
        C(i, j) = simplify(C_ij);
    end
end

fprintf('Coriolis and Centrifugal Matrix C(q, qd):\n');
disp(C);

% The 3 equations of motion

syms q1dd q2dd q3dd real
qdd = [q1dd; q2dd; q3dd];

tau = simplify(B * qdd + C * qd + g0);

fprintf('Equations of Motion (Dynamic Model):\n');
disp(tau);

%% Friction Model (Viscous + Coulomb)

% Symbolic viscous and Coulomb friction coefficients
syms fv1 fv2 fv3 real
syms fs1 fs2 fs3 real

Fv = diag([fv1, fv2, fv3]);
Fs = diag([fs1, fs2, fs3]);

tau = simplify(B * qdd + C * qd + Fv * qd + Fs * sign(qd) + g0);

fprintf('Equations of Motion with Friction:\n');
disp(tau);

%% External End-Effector Wrench h_e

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

% End-effector Geometric Jacobian J(q) = [J_p; J_o] (6x3)
J_ee = computeGeometricJacobian(frames, pe);

% Symbolic external wrench exerted BY the end-effector ON the environment (base frame)
% Ordered [forces; moments] to match J_ee = [J_p; J_o]
syms fex fey fez mux muy muz real
fe  = [fex; fey; fez];
mue = [mux; muy; muz];
h_e = [fe; mue];

tau_ext = J_ee.' * h_e;

% Complete Equations of Motion with Friction and Environment Interaction
tau = simplify(B * qdd + C * qd + g0 + Fv * qd + Fs * sign(qd) + tau_ext);

fprintf('Equations of Motion with External Wrench:\n');
disp(tau);