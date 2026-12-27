function R=M01_practice()
% 先将工作目录切到 AuroraLoop，运行 R=M01_practice;
% 所有温度均为控制体中心温度，表面温度只在稳态重建。
N=5; rho=2700; cp=900; L=.01; A=.01; k=167; h=5000; Q=1000; Tf=40;
dx=L/N; G=k*A/dx; Gb=1/(1/(h*A)+1/(2*G));
D=diff(speye(N),1,1);
W=G*speye(N-1);
K0=D'*W*D;
K=K0; K(end,end)=K(end,end)+Gb;
b=[Q;zeros(N-2,1);Gb*Tf];
c=rho*cp*A*dx; C=c*speye(N);
T=K\b; T0=Tf*ones(N,1);
ref=M01(N);
assert(norm(T-ref.T,inf)<1e-9 && norm(T-(60+Q*(L-ref.x)/(k*A)),inf)<1e-9)
assert(norm(K0*ones(N,1))==0 && rank(full(K0))==N-1 && rank(full(K))==N)
q=-W*D*T;
assert(norm(q-Q,inf)<1e-8 && norm(K*T-b,inf)<1e-8)
R=struct('D',D,'K0',K0,'K',K,'C',C,'b',b,'T',T,'heatFlow',q);
disp('D, K0/G, K, C, [b T], q (W)')
disp(full(D)); disp(full(K0/G)); disp(full(K)); disp(full(C)); disp([b T]); disp(q)
% 广义特征值与模态衰减
[V,E]=eig(full(K),full(C));
[lambda,idx]=sort(diag(E)); V=V(:,idx);
R.modes=table(lambda,1./lambda,'VariableNames',{'lambda_per_s','tau_s'});
disp(R.modes)
R.local=c./full(diag(K)); R.spectral=2/max(lambda);
fprintf('dt local s: '); fprintf(' %.10f',R.local); fprintf('\nEuler spectral limit %.10f s\n',R.spectral)
% 归一化最快模态扰动，仅考察误差放大，避免热源掩盖不稳定性
dt=[.02;.03;.033]; gain=1-dt*lambda(end); amplification=zeros(size(dt));
for i=1:numel(dt)
    e=V(:,end)/norm(V(:,end));
    for step=1:100
        e=e-dt(i)*(C\(K*e));
    end
    amplification(i)=norm(e);
end
R.euler=table(dt,gain,amplification); disp(R.euler)
% 与解析放大倍数核对，极小扰动受双精度舍入限制。
assert(max(abs(amplification-abs(gain).^100)./(1+abs(gain).^100))<1e-10)
assert(amplification(2)<1e-5)
for step=101:150
    e=e-dt(end)*(C\(K*e));
end
R.growth150=norm(e);
assert(R.growth150>1e3 && abs(R.growth150/abs(gain(end))^150-1)<1e-10)
fprintf("0.033 s, 150 steps: %.6f times\n",R.growth150)
% 5 节点半离散 ODE 的矩阵指数解与两种隐式单步结果
t=[1;10;100;1000]; values=zeros(numel(t),4);
for i=1:numel(t)
    d=t(i);
    exact=T+expm(-full(C\K)*d)*(T0-T);
    be=(C+d*K)\(C*T0+d*b);
    cn=(C+d*K/2)\((C-d*K/2)*T0+d*b);
    assert(abs(sum(C*(be-T0))/d-Q+Gb*(be(end)-Tf))<1e-7)
    values(i,:)=[exact(1),be(1),cn(1),be(1)-exact(1)];
end
R.steps=array2table([t,values],'VariableNames',{'time_s','reference_C','BE_C','CN_C','BE_error_K'});
disp(R.steps)
% 同一终点 10 s，逐次缩小时间步。行对应时间，列对应空间节点
steps=[1;10;100;1000]; errors=zeros(numel(steps),2);
for i=1:numel(steps)
    d=10/steps(i); u=T0; v=T0;
    for j=1:steps(i)
        u=(C+d*K)\(C*u+d*b);
        v=(C+d*K/2)\((C-d*K/2)*v+d*b);
    end
    errors(i,:)=[u(1),v(1)]-values(2,1);
end
R.refine=table(10./steps,errors(:,1),errors(:,2),'VariableNames',{'dt_s','BE_error_K','CN_error_K'});
disp(R.refine)
assert(all(abs(errors(end,:))<abs(errors(1,:))))
% 以热源初始斜率和能量闭合作交叉检查
R.slope=C\(b-K*T0);
assert(norm(R.slope-[Q/c;zeros(4,1)])<1e-9)
fprintf('M01 practice PASS\n')
end
