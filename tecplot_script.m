
clear all

%% 参数输入

zone_num = 6;           %一个时间点zone的数量
time_num = 100;         %一个心动周期内时间点的数量
hold_index = [1,2];         %想保留zone的序号，例：想保留2和3组zone，hold_index = [2,3]; 想保留1至7组zone，hold_index = [1:7];如果全保留，hold_index = [1:zone_num]


% 仿真结果中WSS矢量的变量名
WSS_name{1} = 'Wall Shear Stress-1';
WSS_name{2} = 'Wall Shear Stress-2';
WSS_name{3} = 'Wall Shear Stress-3';
Velocity_name{1} = 'X Velocity';
Velocity_name{2} = 'Y Velocity';
Velocity_name{3} = 'Z Velocity';


%% tecplot脚本起手式
script = fopen('tecplot_script.mcr','w+');
fprintf(script,'#!MC 1410\n\n');


%% 删除不需要的zone
if zone_num ~= size(hold_index,2)
    deletzones = '$!DELETEZONES  [';

        for i = 1:time_num
            for j = 1:zone_num
                if ismember(j,hold_index) == 0
                    deletzones = [deletzones,num2str(j+(i-1)*zone_num),','];
                end
            end
        end

    deletzones = [strip(deletzones,'right',','),']\n'];
    fprintf(script,deletzones);
end

%% 计算必要参数
% WSS_Magnitude和Velocity_Magnitude为每个时间中的标量
fprintf(script,['$!ALTERDATA\n  Equation = ''{WSS_Magnitude} = SQRT({',WSS_name{1},'}**2+{',WSS_name{2},'}**2+{',WSS_name{3},'}**2)''\n']);
fprintf(script,['$!ALTERDATA\n  Equation = ''{Velocity_Magnitude} = SQRT({',Velocity_name{1},'}**2+{',Velocity_name{2},'}**2+{',Velocity_name{3},'}**2)''\n']);

%% 循环迭代计算全部参数
index = size(hold_index,2);
AlterData = repmat({'$!AlterData  ['},index,1);
TA_WSS_x = repmat({['  Equation = ''{TA_WSS_x}= (1/',num2str(time_num),')*(']},index,1);
TA_WSS_y = repmat({['  Equation = ''{TA_WSS_y}= (1/',num2str(time_num),')*(']},index,1);
TA_WSS_z = repmat({['  Equation = ''{TA_WSS_z}= (1/',num2str(time_num),')*(']},index,1);
TAWSS = repmat({['  Equation = ''{TAWSS(Pa)}= (1/',num2str(time_num),')*(']},index,1);
TAVelocity = repmat({['  Equation = ''{Velocity(m/s)}= (1/',num2str(time_num),')*(']},index,1);

for j = 1:index
    for i = 1:time_num
        zone_index = j+(i-1)*index;
        AlterData{j} = [AlterData{j},num2str(zone_index),','];
        TA_WSS_x{j} = [TA_WSS_x{j},'{',WSS_name{1},'}[',num2str(zone_index),']+'];
        TA_WSS_y{j} = [TA_WSS_y{j},'{',WSS_name{2},'}[',num2str(zone_index),']+'];
        TA_WSS_z{j} = [TA_WSS_z{j},'{',WSS_name{3},'}[',num2str(zone_index),']+'];
        TAWSS{j} = [TAWSS{j},'{WSS_Magnitude}[',num2str(zone_index),']+'];
        TAVelocity{j} = [TAVelocity{j},'{Velocity_Magnitude}[',num2str(zone_index),']+'];
    end
    AlterData{j} = [strip(AlterData{j},'right',','),']\n'];
    TA_WSS_x{j} = [strip(TA_WSS_x{j} ,'right','+'),')''\n'];
    TA_WSS_y{j} = [strip(TA_WSS_y{j} ,'right','+'),')''\n'];
    TA_WSS_z{j} = [strip(TA_WSS_z{j} ,'right','+'),')''\n'];
    TAWSS{j} = [strip(TAWSS{j} ,'right','+'),')''\n'];
    TAVelocity{j} = [strip(TAVelocity{j} ,'right','+'),')''\n'];
    
    fprintf(script,[AlterData{j},TA_WSS_x{j}]);
    fprintf(script,[AlterData{j},TA_WSS_y{j}]);
    fprintf(script,[AlterData{j},TA_WSS_z{j}]);
    fprintf(script,[AlterData{j},TAWSS{j}]);
    fprintf(script,[AlterData{j},TAVelocity{j}]);
end
fprintf(script,'$!ALTERDATA\n  Equation = ''{TA_WSS_Magnitude} = SQRT({TA_WSS_x}**2+{TA_WSS_y}**2+{TA_WSS_z}**2)''\n');
fprintf(script,'$!ALTERDATA\n  Equation = ''{OSI}=0.5*(1-{TA_WSS_Magnitude}/({TAWSS(Pa)}+1E-12))''\n');
fprintf(script,'$!ALTERDATA\n  Equation = ''{RRT}=1/({TA_WSS_Magnitude}+1E-12)''\n');

fclose(script);









