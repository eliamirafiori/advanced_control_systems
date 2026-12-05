function [Tbe, pe, Rbe] = computeDirectKinematic(q1, q2, q3)
    % computeDirectKinematic  Symbolic direct kinematics for the PRR manipulator (lab_01)
    %
    % Computes the homogeneous transformation from the base frame (base_link) to
    % the end-effector frame (ee) using the Denavit-Hartenberg convention,
    % exactly as derived in lab_01/assignment_01.m.
    %
    % All computations are symbolic. Substitute numeric values afterwards with
    % subs() and double(), e.g.:
    %     syms q1 q2 q3 real
    %     [Tbe, pe, Rbe] = computeDirectKinematic(q1, q2, q3);
    %     T_num = double(subs(Tbe, [q1 q2 q3], [-0.20 0.40 0.60]));
    %
    % Inputs:
    %   q1, q2, q3 - Symbolic joint variables
    %       q1 : prismatic joint displacement along z0  [m]
    %       q2 : revolute joint angle about z1          [rad]
    %       q3 : revolute joint angle about z2          [rad]
    %
    % Outputs:
    %   Tbe - 4x4 symbolic homogeneous transformation matrix (base_link -> ee)
    %   pe  - 3x1 symbolic end-effector position vector [px; py; pz]  [m]
    %   Rbe - 3x3 symbolic end-effector rotation matrix
    %
    % Example:
    %   syms q1 q2 q3 real
    %   [Tbe, pe, Rbe] = computeDirectKinematic(q1, q2, q3);

    %% Fixed link structural dimensions [m] (from URDF geometry)
    a1 = 0.50; % Length of link 1 (prismatic travel offset)
    a2 = 0.40; % Offset of link 2 along x-axis
    a3 = 0.40; % Length of link 3 along z-axis to the end-effector

    %% Denavit-Hartenberg table: [ d | theta | a | alpha ] (lab_01)
    DH_table = [q1,   0,       0,      0;
                0,    q2,      a2,    -pi/2;
                0,    q3,      0,      pi/2];

    %% General homogeneous transformation matrix (standard DH)
    % A = [cos(theta) -sin(theta)*cos(alpha)  sin(theta)*sin(alpha)  a*cos(theta);
    %      sin(theta)  cos(theta)*cos(alpha) -cos(theta)*sin(alpha)  a*sin(theta);
    %      0           sin(alpha)             cos(alpha)              d;
    %      0           0                      0                       1];
    A = zeros(4, 4, 3);
    for i = 1:3
        d   = DH_table(i, 1);
        th  = DH_table(i, 2);
        a   = DH_table(i, 3);
        al  = DH_table(i, 4);

        A(:,:,i) = [cos(th),  -sin(th)*cos(al),  sin(th)*sin(al),  a*cos(th);
                    sin(th),   cos(th)*cos(al), -cos(th)*sin(al),  a*sin(th);
                    0,         sin(al),          cos(al),            d;
                    0,         0,                 0,                 1];
    end

    A01 = A(:,:,1);
    A12 = A(:,:,2);
    A23 = A(:,:,3);

    %% Base frame offset transformation (URDF base_link -> DH frame 0)
    % 0.15 m pedestal + 0.50 m link_1 housing offset along z = 0.65 m
    Ab0 = [1 0 0  0;
           0 1 0  0;
           0 0 1  0.15 + a1;
           0 0 0  1];

    %% End-effector tool frame transformation (DH frame 3 -> 'ee' body)
    % 0.40 m along z3 to the tool tip
    A3e = [1 0 0  0;
           0 1 0  0;
           0 0 1  a3;
           0 0 0  1];

    %% Complete transformation from base_link to end-effector
    Tbe = simplify(Ab0 * A01 * A12 * A23 * A3e);

    pe  = Tbe(1:3, 4); % End-effector position vector [px; py; pz]
    Rbe = Tbe(1:3, 1:3); % End-effector rotation matrix
end



function [q_branch1, q_branch2] = computeInverseKinematics(px_d, py_d, pz_d)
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

    %% Fixed link structural dimensions [m] (from URDF geometry, lab_01)
    a1 = 0.50;
    a2 = 0.40;
    a3 = 0.40;
    base_z_offset = 0.15 + a1; % 0.65 m

    %% Radial projection on the xy plane
    r = sqrt(px_d^2 + py_d^2);

    %% Joint 2: rotation in the horizontal xy plane (common to both branches)
    q2 = atan2(py_d, px_d);

    %% Joint 3: elevation angle - two trigonometric branches
    sin_q3 = (r - a2) / a3;

    q3_branch1 = asin(sin_q3);        % Branch 1 (Elbow Up)
    q3_branch2 = pi - asin(sin_q3);   % Branch 2 (Elbow Down)

    %% Joint 1: prismatic vertical translation
    q1_branch1 = pz_d - a3*cos(q3_branch1) - base_z_offset;
    q1_branch2 = pz_d - a3*cos(q3_branch2) - base_z_offset;

    %% Pack solutions as column vectors [q1; q2; q3]
    q_branch1 = [q1_branch1; q2; q3_branch1];
    q_branch2 = [q1_branch2; q2; q3_branch2];
end



function [JG, JGv, JGw] = computeGeometricJacobian(q1, q2, q3)
% computeGeometricJacobian  Symbolic geometric Jacobian [P R R] (lab_01)
%
% Computes the 6x3 geometric Jacobian mapping joint velocities to end-effector
% spatial velocity, ordered as [JGv; JGw] (linear then angular), exactly as
% derived in lab_01/assignment_01.m.
%
% All computations are symbolic. Substitute numeric values afterwards with
% subs() and double().
%
% Inputs:
%   q1, q2, q3 - Symbolic joint variables
%
% Outputs:
%   JG  - 6x3 symbolic geometric Jacobian [JGv; JGw]
%   JGv - 3x3 symbolic linear-velocity part
%   JGw - 3x3 symbolic angular-velocity part
%
% Column definitions:
%   Joint 1 (Prismatic):  jp1 = z0
%   Joint 2 (Revolute):   jp2 = z1 x (pe - p1),  jo2 = z1
%   Joint 3 (Revolute):   jp3 = z2 x (pe - p2),  jo3 = z2
%
% Example:
%   syms q1 q2 q3 real
%   [JG, JGv, JGw] = computeGeometricJacobian(q1, q2, q3);
%   JG_num = double(subs(JG, [q1 q2 q3], [-0.20 0.40 0.60]));

    %% Fixed link structural dimensions [m]
    a1 = 0.50;
    a2 = 0.40;
    a3 = 0.40;

    %% Direct kinematics (symbolic) to obtain pe and intermediate frames
    [Tbe, pe, ~] = computeDirectKinematic(q1, q2, q3);

    %% Base frame offset transformation (base_link -> DH frame 0)
    Ab0 = [1 0 0  0;
           0 1 0  0;
           0 0 1  0.15 + a1;
           0 0 0  1];

    %% DH matrices (symbolic)
    DH_table = [q1,   0,       0,      0;
                0,    q2,      a2,    -pi/2;
                0,    q3,      0,      pi/2];
    A = zeros(4, 4, 3);
    for i = 1:3
        d   = DH_table(i, 1);
        th  = DH_table(i, 2);
        a   = DH_table(i, 3);
        al  = DH_table(i, 4);
        A(:,:,i) = [cos(th),  -sin(th)*cos(al),  sin(th)*sin(al),  a*cos(th);
                    sin(th),   cos(th)*cos(al), -cos(th)*sin(al),  a*sin(th);
                    0,         sin(al),          cos(al),            d;
                    0,         0,                 0,                 1];
    end
    A01 = A(:,:,1);
    A12 = A(:,:,2);

    %% Joint axes and origins expressed in the base frame
    % Joint 1: Prismatic along z0
    z0 = Ab0(1:3, 3);
    p0 = Ab0(1:3, 4);

    % Joint 2: Revolute about z1  (frame 1 = Ab0*A01)
    Ab1 = Ab0 * A01;
    z1  = Ab1(1:3, 3);
    p1  = Ab1(1:3, 4);

    % Joint 3: Revolute about z2  (frame 2 = Ab0*A01*A12)
    Ab2 = Ab0 * A01 * A12;
    z2  = Ab2(1:3, 3);
    p2  = Ab2(1:3, 4);

    %% Linear-velocity Jacobian columns JGv
    jp1 = z0;
    jp2 = cross(z1, pe - p1);
    jp3 = cross(z2, pe - p2);
    JGv = simplify([jp1, jp2, jp3]);

    %% Angular-velocity Jacobian columns JGw
    jo1 = zeros(3, 1);
    jo2 = z1;
    jo3 = z2;
    JGw = simplify([jo1, jo2, jo3]);

    %% Full geometric Jacobian [JGv; JGw]
    JG = simplify([JGv; JGw]);
end



function [JA, JAv, JAw, euler_angles] = computeAnalyticalJacobian(q1, q2, q3)
% computeAnalyticalJacobian  Symbolic analytical Jacobian (ZYZ Euler angles) (lab_01)
%
% Computes the 6x3 analytical Jacobian mapping joint velocities to
% [linear end-effector velocity; ZYZ Euler angle rates], exactly as derived
% in lab_01/assignment_01.m.
%
% All computations are symbolic. Substitute numeric values afterwards with
% subs() and double().
%
% Inputs:
%   q1, q2, q3 - Symbolic joint variables
%
% Outputs:
%   JA          - 6x3 symbolic analytical Jacobian [JAv; JAw]
%   JAv         - 3x3 symbolic translational part  d(pe)/dq
%   JAw         - 3x3 symbolic Euler-rate part     d([phi;theta;psi])/dq
%   euler_angles- 3x1 symbolic ZYZ Euler angles [phi; theta; psi]
%
% ZYZ convention: R = Rz(phi) * Ry(theta) * Rz(psi), extracted from Rbe:
%   phi   = atan2(Rbe(2,3), Rbe(1,3))
%   theta = atan2(sqrt(Rbe(1,3)^2 + Rbe(2,3)^2), Rbe(3,3))
%   psi   = atan2(Rbe(3,2), -Rbe(3,1))
%
% Example:
%   syms q1 q2 q3 real
%   [JA, JAv, JAw, eul] = computeAnalyticalJacobian(q1, q2, q3);
%   JA_num = double(subs(JA, [q1 q2 q3], [-0.20 0.40 0.60]));

    %% Fixed link structural dimensions [m]
    a1 = 0.50;
    a2 = 0.40;
    a3 = 0.40;

    %% Direct kinematics (symbolic)
    [~, pe, Rbe] = computeDirectKinematic(q1, q2, q3);

    %% Extract ZYZ Euler angles from the symbolic rotation matrix Rbe
    % R = Rz(phi) * Ry(theta) * Rz(psi)
    phi_euler   = atan2(Rbe(2,3), Rbe(1,3));
    theta_euler = atan2(sqrt(Rbe(1,3)^2 + Rbe(2,3)^2), Rbe(3,3));
    psi_euler   = atan2(Rbe(3,2), -Rbe(3,1));

    euler_angles = [phi_euler; theta_euler; psi_euler];

    %% Translational Analytical Jacobian: JAv = d(pe)/dq
    JAv = jacobian(pe, [q1, q2, q3]);

    %% Euler-angle-rate Analytical Jacobian: JAw = d(euler_angles)/dq
    JAw = jacobian(euler_angles, [q1, q2, q3]);

    %% Complete analytical Jacobian [JAv; JAw]
    JA = simplify([JAv; JAw]);

    JAv = simplify(JAv);
    JAw = simplify(JAw);
end
