classdef AuroraTest < matlab.unittest.TestCase
methods(TestClassSetup)
function projectPath(t)
 t.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(fileparts(mfilename("fullpath")))));
end
end
methods(Test)
function slab(t)
 a=M01;
 t.verifyEqual([a.G a.Gb a.surface a.T(1) a.T(end)],...
 [835 48.55 65.99 60 65.39 60.60],'AbsTol',.005);
 t.verifyEqual(a.T,60+1000*(.01-a.x)/1.67,'AbsTol',1e-9);
end
function falseConvergence(t)
 a=M01(5,true); b=M01(10,true);
 t.verifyEqual(a.balance,0,'AbsTol',1e-9);
 t.verifyEqual(60-a.T(end)+1000/1670,1000/1670,'AbsTol',1e-9);
 t.verifyEqual(60+1000/1670-a.T(end),2*(60+1000/3340-b.T(end)),'AbsTol',1e-9);
 t.verifyGreaterThan(65.988-a.surface(1),.59);
end
function plateSymmetry(t)
 a=M02;
 t.verifyEqual(a.top,flipud(a.top),'AbsTol',1e-8);
 t.verifyEqual(a.balance,0,'AbsTol',1e-7);
end
function uniform3d(t)
 a=M03(10,5,.01,.1);
 t.verifyEqual(a.top,(60+10/1.67)*ones(10),'AbsTol',1e-8);
end
function localized3d(t)
 a=M03(10,2); b=M03(20,4); c=M03(40,8);
 t.verifyLessThan(abs(c.peak-b.peak),abs(b.peak-a.peak));
 t.verifyEqual(mean(c.top,'all'),60+3/1.67,'AbsTol',1e-7);
 t.verifyEqual(c.balance,0,'AbsTol',1e-7);
end
function channel(t)
 a=M04; b=M04(2,0); c=M04(2000);
 t.verifyEqual(a.T(end),40+1000/140,'AbsTol',1e-9);
 t.verifyEqual(b.T,40*ones(1,41),'AbsTol',1e-10);
 t.verifyLessThan(c.T(end)-40,.008);
 t.verifyError(@()M04(0),'MATLAB:expectedPositive');
end
function coupled(t)
 a=M05; b=M04;
 t.verifyEqual(a.fluid(end),b.T(end),'AbsTol',1e-8);
 t.verifyLessThan(max(abs([a.balance a.interface])),1e-8);
 t.verifyGreaterThan(min(a.exchange),0);
end
function blocked(t)
 a=M06; b=M06([3 3],10);
 t.verifyEqual(a.q,[2 8],'AbsTol',1e-10);
 t.verifyEqual(a.dp/b.dp,2.56,'AbsTol',1e-10);
 c=M07(1,[512 32*ones(1,7)]);
 t.verifyLessThan(c.total,10);
 t.verifyGreaterThan(c.q(2),1.25);
 t.verifyEqual(c.q(2)/c.q(1),4,'AbsTol',1e-10);
end
function loop(t)
 a=M07;
 t.verifyEqual([a.total a.dp a.pump],[10 75 25],'AbsTol',1e-9);
 t.verifyLessThan(max(abs(a.balance)),1e-7);
 t.verifyEqual(700*(a.hot-a.cold),8025,'AbsTol',1e-7);
end
function freezeScreen(t)
 a=M07(1,32*ones(1,8),4000);
 t.verifyLessThan(a.cold,0);
end
function transient(t)
 a=M08(2); b=M08(1); c=M08(.5);
 t.verifyLessThan(max(abs(c.energy)),1e-7);
 t.verifyLessThan(max(abs(b.T-c.T(1:2:end,:)),[],'all'),max(abs(a.T-b.T(1:2:end,:)),[],'all'));
 t.verifyGreaterThan(max(c.junction),85);
 t.verifyGreaterThan(min(c.T,[],'all'),0);
end
function optimize(t)
 a=M09;
 t.verifyEqual(a.peak,85*ones(size(a.peak)),'AbsTol',1e-8);
 t.verifyLessThan(a.minimum,min(a.mass([1 end])));
end
function developed(t)
 a=M10(5,50); b=M10(10,100); c=M10(20,200);
 % 矩形管充分发展解析级数，宽窄比 3
 j=1:2:101;
 exact=12*.001*.1*(2/60000/40)/(.003*.001^3*(1-64/pi^5*sum(tanh(1.5*pi*j)./j.^5)));
 t.verifyLessThan(abs(c.dp/exact-1),.02);
 t.verifyLessThan(abs(c.dp-b.dp),abs(b.dp-a.dp));
 t.verifyLessThan(abs(c.wall(end)-b.wall(end)),abs(b.wall(end)-a.wall(end)));
 t.verifyLessThan(max(abs([c.bulkError c.flowError c.balance])),1e-8);
 t.verifyGreaterThan(min(c.velocity,[],'all'),0);
 t.verifyGreaterThan(max(abs(c.wallError)),.1);
end
end
end
