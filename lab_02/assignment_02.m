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
g = -9.81 * [0 0 1];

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

pd_l1 = J_p_l1 * qd;
w_l1 = J_o_l1 * qd;

tau_1 = 1/2 * m_l1 * (pd_l1.') * pd_l1 ...
        + 1/2 * w_l1.' * (Rb1 *  I_l1 * Rb1.') * w_l1;

% Link 2
% To compute linear and angular velocity we use the Geometric Jacobian
% For Link 2 we take into consideration the first 2 columns of J
J_p_l2 = [z0, cross(z1, p_l2 - p1), zeros(3,1)];
J_o_l2 = [zeros(3,1), z1, zeros(3,1)];

pd_l2 = J_p_l2 * qd;
w_l2 = J_o_l2 * qd;

tau_2 = 1/2 * m_l1 * (pd_l2.') * pd_l2 ...
        + 1/2 * w_l2.' * (Rb2 *  I_l2 * Rb2.') * w_l2;

% Link 3
% To compute linear and angular velocity we use the Geometric Jacobian
% For Link 3 we take into consideration all the columns of J
J_p_l3 = [z0, cross(z1, p_l3 - p1), cross(z2, p_l3 - p2)];
J_o_l3 = [zeros(3,1), z1, z2];

pd_l3 = J_p_l3 * qd;
w_l3 = J_o_l3 * qd;

tau_3 = 1/2 * m_l1 * (pd_l3.') * pd_l3 ...
        + 1/2 * w_l3.' * (Rb3 *  I_l3 * Rb3.') * w_l3;

% Total Kinetic Energy

tau = simplify(tau_1 + tau_2 + tau_3);

fprintf("Total Kinetic Energy:\n");
disp(tau);

% Manipulator Inertia Matrix B(q) (Slides 18-19, 22-23):
% T = 1/2 * dq^T * B(q) * dq
% B(q) = sum_i [ m_li * (J_P^li)^T * J_P^li + (J_O^li)^T * R_i * I_li^i * R_i^T * J_O^li ]
B1 = simplify(m_l1 * (J_p_l1.' * J_p_l1) + J_o_l1.' * (Rb1 * I_l1 * Rb1.') * J_o_l1);
B2 = simplify(m_l2 * (J_p_l2.' * J_p_l2) + J_o_l2.' * (Rb2 * I_l2 * Rb2.') * J_o_l2);
B3 = simplify(m_l3 * (J_p_l3.' * J_p_l3) + J_o_l3.' * (Rb3 * I_l3 * Rb3.') * J_o_l3);

B = simplify(B1 + B2 + B3);
tau_alternative = simplify(1/2 * qd.' * B * qd);

fprintf("Total Kinetic Energy Alternative:\n");
disp(tau_alternative);

% Check discrepancies
diff_tau = simplify(tau - tau_alternative);

if isequal(diff_tau, sym(0))
    fprintf('Kinetic Energy: OK\n');
else
    fprintf('Kinetic Energy: ERROR\n');
end

%% Potential Energy
% Gravitational potential energy of link i (Slide 20):
% U_li = - m_li * g0^T * p_li
U_l1 = simplify(- m_l1 * (g0.' * p_l1));
U_l2 = simplify(- m_l2 * (g0.' * p_l2));
U_l3 = simplify(- m_l3 * (g0.' * p_l3));

% Total gravitational potential energy (Slide 20): U = sum_i U_li
U_total = simplify(U_l1 + U_l2 + U_l3);

% Gravity generalized force vector g(q) = (dU/dq)^T (Slide 25)
g1 = simplify(diff(U_total, q1));
g2 = simplify(diff(U_total, q2));
g3 = simplify(diff(U_total, q3));
g_vec = [g1; g2; g3];

% Alternative calculation from partial linear Jacobians (Slide 26):
% g_i(q) = - sum_j m_lj * g0^T * j_Pi^lj(q)
g1_J = simplify(- (m_l1*g0.'*J_P_l1(:,1) + m_l2*g0.'*J_P_l2(:,1) + m_l3*g0.'*J_P_l3(:,1)));
g2_J = simplify(- (m_l1*g0.'*J_P_l1(:,2) + m_l2*g0.'*J_P_l2(:,2) + m_l3*g0.'*J_P_l3(:,2)));
g3_J = simplify(- (m_l1*g0.'*J_P_l1(:,3) + m_l2*g0.'*J_P_l2(:,3) + m_l3*g0.'*J_P_l3(:,3)));
g_vec_J = [g1_J; g2_J; g3_J];

fprintf('\n--- Potential Energy & Gravity Vector g(q) (Slides 20, 25) ---\n');
fprintf('Potential Energy of Link 1 U_l1 [J]:\n'); disp(U_l1);
fprintf('Potential Energy of Link 2 U_l2 [J]:\n'); disp(U_l2);
fprintf('Potential Energy of Link 3 U_l3 [J]:\n'); disp(U_l3);
fprintf('Total Potential Energy U(q) [J]:\n');     disp(U_total);
fprintf('Gravity Generalized Force Vector g(q):\n'); disp(g_vec);

% Check on potential energy derivations:
g_equiv_check = simplify(g_vec - g_vec_J);
fprintf('Gravity vector equivalence check (g_from_U - g_from_J == 0):\n');
disp(g_equiv_check);
