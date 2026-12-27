function s=M07(speed,K,Q,A)
% 8 支路等功率，泵压差 kPa，流量 L/min，理想等温辐射面
if nargin<1, speed=1; end
if nargin<2, K=32*ones(1,8); end
if nargin<3, Q=8000; end
if nargin<4, A=15; end
assert(numel(K)==8 && speed>0 && Q>=0 && A>0)
net=M06(K,1);
s.total=sqrt(100*speed^2/(.25+.25+net.Keq));
s.dp=100*speed^2-.25*s.total^2;
net=M06(K,s.total);
s.q=net.q; s.hydraulic=s.dp*s.total/60;
s.pump=s.hydraulic/.5; % 总效率 50%，所有耗电最终入液
s.C=70*s.total;
s.radiation=.9*5.670374419e-8*A;
s.mean=((Q+s.pump)/s.radiation)^.25-273.15;
s.hot=s.mean+(Q+s.pump)/(2*s.C);
s.cold=2*s.mean-s.hot;
s.inlet=s.cold+s.pump/s.C;
s.outlet=s.inlet+Q/8./(70*s.q);
% 教学拟合只针对每卡 1 kW 的参考温差，按热负荷线性缩放
s.junction=(s.inlet+s.outlet)/2+Q/8000*(6.51+23.49*(s.q/1.5).^(-.8));
s.balance=[sum(s.q)-s.total,s.dp-.25*s.total^2-net.dp,...
    sum(s.q.*s.outlet)/s.total-s.hot,s.radiation*(s.mean+273.15)^4-Q-s.pump];
end
