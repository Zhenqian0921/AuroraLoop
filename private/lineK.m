function K=lineK(n)
% 单位热导、两端绝热的链式矩阵
D=diff(speye(n),1,1);
K=D'*D;
end
