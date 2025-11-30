function Vect_b = body2navi(Q_nb,Vect_b)

% Rotation of a vector from body frame to navigation frame with quaternion
% Vector in pure quaternion form
Quat_n = [0, Vect_b(1), Vect_b(2), Vect_b(3)];

% rotation from body to navigation -> V_n = conj(Q_NB) * V_b * Q_NB
Q_MULT_P = q_multi(Quat_n, Q_nb);
quat_b = q_multi(conj_q(Q_nb), Q_MULT_P);

% from pure quaternion to vector
Vect_b = [quat_b(2), quat_b(3), quat_b(4)];
end