function mpc = pf4_family_eps3e-3
%% 4-bus analytic family at eps = 3e-3: all 20 solutions real
%% Lossless all-PV network; certified solution count in README.
mpc.version = '2';
mpc.baseMVA = 100;
%% bus_i type Pd Qd Gs Bs area Vm Va baseKV zone Vmax Vmin
mpc.bus = [
	1	3	0	0	0	0	1	1	0	110	1	1.1	0.9;
	2	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	3	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	4	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
];
%% bus Pg Qg Qmax Qmin Vg mBase status Pmax Pmin
mpc.gen = [
	1	0	0	9999	-9999	1	100	1	9999	-9999;
	2	0.00246475150877	0	9999	-9999	1	100	1	9999	-9999;
	3	0.00246475150877	0	9999	-9999	1	100	1	9999	-9999;
	4	0.00246475150877	0	9999	-9999	1	100	1	9999	-9999;
];
%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax
mpc.branch = [
	1	2	0	0.998502246630055	0	0	0	0	0	0	1	-360	360;
	1	3	0	0.998442429809497	0	0	0	0	0	0	1	-360	360;
	1	4	0	0.998472337323894	0	0	0	0	0	0	1	-360	360;
	2	3	0	1.0014721640812	0	0	0	0	0	0	1	-360	360;
	2	4	0	1.00144207659029	0	0	0	0	0	0	1	-360	360;
	3	4	0	1.00150225338007	0	0	0	0	0	0	1	-360	360;
];
