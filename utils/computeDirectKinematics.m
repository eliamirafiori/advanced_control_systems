function [Tbe, pe, Rbe] = computeDirectKinematics(DH, a)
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
    %   DH - Denavit-Hartenberg table
    %   a - Fixed link structural dimensions [m] (from URDF geometry)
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
    %   [Tbe, pe, Rbe] = computeDirectKinematisc(q1, q2, q3);
    
    %% Fixed link structural dimensions [m] (from URDF geometry)
    a1 = a(1); % Length of link 1 (prismatic travel offset)
    a2 = a(2); % Offset of link 2 along x-axis
    a3 = a(3); % Length of link 3 along z-axis to the end-effector
    
    % Intermediate transformation matrices between consecutive DH frames
    A01 = subs(A, [d theta a alpha], DH(1,:));
    A12 = subs(A, [d theta a alpha], DH(2,:));
    A23 = subs(A, [d theta a alpha], DH(3,:));
    
    % Base frame offset transformation (URDF base_link to DH frame 0):
    % 0.15 m pedestal + 0.50 m link_1 housing offset along z
    Ab0 = [ 1 0 0  0;
            0 1 0  0;
            0 0 1  0.15 + a1;
            0 0 0  1];
    
    % End-effector tool frame transformation (DH frame 3 to 'ee' body):
    % 0.40 m along z3 to tool tip
    A3e = [ 1 0 0  0;
            0 1 0  0;
            0 0 1  a3;
            0 0 0  1];
    
    % Complete transformation from base_link to end-effector
    T03 = A01 * A12 * A23;
    Tbe = simplify(Ab0 * T03 * A3e);
    
    pe  = Tbe(1:3, 4);   % End-effector position vector [px; py; pz]
    Rbe = Tbe(1:3, 1:3); % End-effector rotation matrix
end