
clear all
close all

%% 参数输入

zone_num = 5;           %一个时间点zone的数量
time_num = 8;         %一个心动周期内时间点的数量
hold_index = [1,2];     %想保留zone的序号，必须只能保留1个流体域和1个壁面区域，例：想保留2和3组zone，hold_index = [2,3]; 想保留1至7组zone，hold_index = [1:7];如果全保留，hold_index = [1:zone_num]
var_num = 37;

cut_body_num = 2;
cut_wall_num = 1;

% 时间设置
start_time = 0.03;      %初始时间
delta_time = 0.03;      %时间差

% hold_zone_index中壁面和流体域的顺序(只保留壁面和流体域，顺序只能是1和2)
body_index = 1;
wall_index = 2;

% 仿真结果中WSS矢量的变量名
WSS_name{1} = 'Wall Shear Stress-1';
WSS_name{2} = 'Wall Shear Stress-2';
WSS_name{3} = 'Wall Shear Stress-3';
Velocity_name{1} = 'X Velocity';
Velocity_name{2} = 'Y Velocity';
Velocity_name{3} = 'Z Velocity';

%% 时均参数计算脚本
script = fopen('1_TA_and_Time_Set.mcr','w+');
fprintf(script,'#!MC 1410\n\n');
% 删除不需要的zone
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

% WSS_Magnitude和Velocity_Magnitude为每个时间中的标量
ALTERDATA_nodal = '  ValueLocation = Nodal\n  IgnoreDivideByZero = Yes\n';
fprintf(script,['$!ALTERDATA\n  ',ALTERDATA_nodal,'Equation = ''{WSS_Magnitude} = SQRT({',WSS_name{1},'}**2+{',WSS_name{2},'}**2+{',WSS_name{3},'}**2)''\n']);
fprintf(script,['$!ALTERDATA\n  ',ALTERDATA_nodal,'Equation = ''{Velocity_Magnitude} = SQRT({',Velocity_name{1},'}**2+{',Velocity_name{2},'}**2+{',Velocity_name{3},'}**2)''\n']);

% 循环迭代计算全部参数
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
    fprintf(script,[AlterData{j},ALTERDATA_nodal,TAWSS{j}]);
    fprintf(script,[AlterData{j},ALTERDATA_nodal,TAVelocity{j}]);
end
fprintf(script,'$!ALTERDATA\n  Equation = ''{TA_WSS_Magnitude} = SQRT({TA_WSS_x}**2+{TA_WSS_y}**2+{TA_WSS_z}**2)''\n');
fprintf(script,['$!ALTERDATA\n  ',ALTERDATA_nodal,'Equation = ''{OSI}=0.5*(1-{TA_WSS_Magnitude}/({TAWSS(Pa)}+1E-12))''\n']);
fprintf(script,['$!ALTERDATA\n  ',ALTERDATA_nodal,'Equation = ''{RRT}=1/({TA_WSS_Magnitude}+1E-12)''\n']);
fprintf(script,['$!ALTERDATA\n  ',ALTERDATA_nodal,'Equation = ''{cut-body}=0''\n']);
fprintf(script,['$!ALTERDATA\n  ',ALTERDATA_nodal,'Equation = ''{cut-wall}=0''\n']);

TimeSet = '$!ExtendedCommand\n  CommandProcessorID = ''Strand Editor''\n';
for i = 1:time_num
    fprintf(script,[TimeSet,'Command = ''ZoneSet=',num2str((i-1)*index+1),'-',num2str(i*index),';AssignStrands=FALSE;AssignSolutionTime=TRUE;TimeValue=',num2str((i-1)*start_time+delta_time),';TimeOption=SingleValue;''\n']);
end
fprintf(script,['$!GlobalTime SolutionTime = ',num2str(start_time),'\n']);

fclose(script);

%% 数据导出脚本（在tecplot中使用pick and change后）
currentPath = pwd;
folderName = 'data';
folderPath = fullfile(currentPath, folderName);
if ~exist(folderPath, 'dir')
    % 如果文件夹不存在，创建文件夹
    mkdir(folderPath);
end
script = fopen('2_Export_data.mcr','w+');
fprintf(script,'#!MC 1410\n\n');
fprintf(script,[AlterData{body_index},'Equation = ''{cut-body}={cut-body}[',num2str(body_index),']''\n']);
fprintf(script,[AlterData{wall_index},'Equation = ''{cut-wall}={cut-wall}[',num2str(wall_index),']''\n']);

fprintf(script,'$!Blanking Value{Include = Yes}\n');
fprintf(script,'$!Blanking Value{ValueBlankCellMode = PrimaryValue}\n');
fprintf(script,['$!Blanking Value{Constraint 1 {VarA = ',num2str(11+var_num),'}}\n']);
fprintf(script,'$!Blanking Value{Constraint 1 {RelOp = NotEqualTo}}\n$!RedrawAll\n');
fprintf(script,'$!Blanking Value{Constraint 1 {Include = No}}\n');
fprintf(script,['$!Blanking Value{Constraint 2 {VarA = ',num2str(12+var_num),'}}\n']);
fprintf(script,'$!Blanking Value{Constraint 2 {RelOp = NotEqualTo}}\n$!RedrawAll\n');
fprintf(script,'$!Blanking Value{Constraint 2 {Include = No}}\n');

for j = 1:time_num
    fprintf(script,'$!Blanking Value{Constraint 1 {Include = Yes}}\n');
    if cut_body_num > 0
        for i = 1:cut_body_num
            fprintf(script,['$!Blanking Value{Constraint 1 {ValueCutoff = ',num2str(i),'}}\n']);
            fprintf(script,['$!ExtendedCommand \n  CommandProcessorID = ''EXTRACTBLANKEDZONES''\n  Command = ''ZONES = [',num2str((j-1)*index+body_index),']''\n']);
            cut_body_index(i,j) = index*time_num+(j-1)*(cut_body_num+cut_wall_num)+i;
        end
    end
    fprintf(script,'$!Blanking Value{Constraint 1 {Include = No}}\n');
    
    fprintf(script,'$!Blanking Value{Constraint 2 {Include = Yes}}\n');
    if cut_wall_num > 0
        for i = 1:cut_wall_num
            fprintf(script,['$!Blanking Value{Constraint 2 {ValueCutoff = ',num2str(i),'}}\n']);
            fprintf(script,['$!ExtendedCommand \n  CommandProcessorID = ''EXTRACTBLANKEDZONES''\n  Command = ''ZONES = [',num2str((j-1)*index+wall_index),']''\n']);
            cut_wall_index(i,j) = index*time_num+(j-1)*(cut_body_num+cut_wall_num)+cut_body_num+i;
        end
    end
    fprintf(script,'$!Blanking Value{Constraint 2 {Include = No}}\n');
end

if cut_body_num > 0
    for i = 1:cut_body_num
        cut_body_index_str{i} = strjoin(arrayfun(@num2str, cut_body_index(i,:), 'UniformOutput', false), ',');
        fprintf(script,[TimeSet,'Command = ''ZoneSet=',cut_body_index_str{i},';AssignStrands=TRUE;StrandValue=',num2str(index+i),';AssignSolutionTime=FALSE;''\n']);
    end
end

if cut_wall_num > 0
    for i = 1:cut_wall_num
        cut_wall_index_str{i} = strjoin(arrayfun(@num2str, cut_wall_index(i,:), 'UniformOutput', false), ',');
        fprintf(script,[TimeSet,'Command = ''ZoneSet=',cut_wall_index_str{i},';AssignStrands=TRUE;StrandValue=',num2str(index+cut_body_num+i),';AssignSolutionTime=FALSE;''\n']);
    end
end

% 数据导出
body_name = 'body_data_';
wall_name = 'wall_data_';
export_var_body_index = [2,7]+var_num;
export_var_body_index_str = strjoin(arrayfun(@num2str, export_var_body_index, 'UniformOutput', false), ',');
export_var_wall_index = [1,6,9,10]+var_num;
export_var_wall_index_str = strjoin(arrayfun(@num2str, export_var_wall_index, 'UniformOutput', false), ',');
export_cav_path_script = strrep(folderPath,'\','\\');
ExtendedCommand = '$!ExtendedCommand \n  CommandProcessorID = ''excsv''\n';
for j = 1:time_num
    if cut_body_num > 0
        for i = 1:cut_body_num
            fprintf(script,[ExtendedCommand,'  Command = ''VarNames:FrOp=1:ZnCount=1:ZnList=[',num2str(cut_body_index(i,j)),']:VarCount=',num2str(length(export_var_body_index)),':VarList=[',export_var_body_index_str,']:ValSep=",":FNAME="',export_cav_path_script,'\\',body_name,num2str(i),'_',num2str((j-1)*start_time+delta_time),'.csv"''\n']);
        end
    end
    if cut_wall_num > 0
        for i = 1:cut_wall_num
            fprintf(script,[ExtendedCommand,'  Command = ''VarNames:FrOp=1:ZnCount=1:ZnList=[',num2str(cut_wall_index(i,j)),']:VarCount=',num2str(length(export_var_wall_index)),':VarList=[',export_var_wall_index_str,']:ValSep=",":FNAME="',export_cav_path_script,'\\',wall_name,num2str(i),'_',num2str((j-1)*start_time+delta_time),'.csv"''\n']);
        end
    end
end

% fprintf(script,['$!DELETEZONES  [',strjoin(arrayfun(@num2str,[index*time_num+1:index*time_num+(cut_body_num+cut_wall_num)*time_num], 'UniformOutput', false), ','),']\n']);
fclose(script);

%% 数据计算
body_file_path = [folderPath,'\',body_name];
wall_file_path = [folderPath,'\',wall_name];
for j = 1:time_num
    time(j) = (j-1)*start_time+delta_time;
    if cut_body_num > 0
        for i = 1:cut_body_num
            body_file = [body_file_path,num2str(i),'_',num2str(time(j)),'.csv'];
            if ~exist(body_file,'file')
                error([body_file,'文件不存在'])
            end
            body_data = importdata(body_file);
            if body_data.textdata{1}~="Velocity_Magnitude" || body_data.textdata{2}~="Velocity(m/s)"
                error('数据导出错误或变量数量输入错误')
            end
            body_results(j,i*3-2) = max(body_data.data(:,1));
            body_results(j,i*3-1) = min(body_data.data(:,1));
            body_results(j,i*3) = mean(body_data.data(:,1));
            if j == 1
                TA_body_results(1,i) = max(body_data.data(:,2));
                TA_body_results(2,i) = min(body_data.data(:,2));
                TA_body_results(3,i) = mean(body_data.data(:,2));
            end
        end
    end
    
    if cut_wall_num > 0
        for i = 1:cut_wall_num
            wall_file = [wall_file_path,num2str(i),'_',num2str(time(j)),'.csv'];
            if ~exist(wall_file,'file')
                error([wall_file,'文件不存在'])
            end
            wall_data = importdata(wall_file);
            if wall_data.textdata{1}~="WSS_Magnitude" || wall_data.textdata{2}~="TAWSS(Pa)" || wall_data.textdata{3}~="OSI" || wall_data.textdata{4}~="RRT"
                error('数据导出错误或变量数量输入错误')
            end
            wall_results(j,i*3-2) = max(wall_data.data(:,1));
            wall_results(j,i*3-1) = min(wall_data.data(:,1));
            wall_results(j,i*3) = mean(wall_data.data(:,1));
            if j == 1
                for n = 1:3
                    TA_wall_results(1,(i-1)*3+n) = max(wall_data.data(:,n+1));
                    TA_wall_results(2,(i-1)*3+n) = min(wall_data.data(:,n+1));
                    TA_wall_results(3,(i-1)*3+n) = mean(wall_data.data(:,n+1));
                end
            end
        end
    end
end

if cut_body_num > 0
    columnNames_body{1} = 'Time';
    for i = 1:cut_body_num
        columnNames_body{i*3-1} = ['B',num2str(i),'-Max-V',];
        columnNames_body{i*3} = ['B',num2str(i),'-Min-V',];
        columnNames_body{i*3+1} = ['B',num2str(i),'-Ave-V',];
        columnNames_TA{i} =  ['B',num2str(i),'-TA-V',];
    end
    All_body_results = [time.',body_results];
    All_body_results = [columnNames_body;num2cell(All_body_results)];
end

if cut_wall_num > 0
    columnNames_wall{1} = 'Time';
    for i = 1:cut_wall_num
        columnNames_wall{i*3-1} = ['W',num2str(i),'-Max-WSS',];
        columnNames_wall{i*3} = ['W',num2str(i),'-Min-WSS',];
        columnNames_wall{i*3+1} = ['W',num2str(i),'-Ave-WSS',];
        columnNames_TA{cut_body_num+(i-1)*3+1} =  ['W',num2str(i),'-TA-WSS',];
        columnNames_TA{cut_body_num+(i-1)*3+2} =  ['W',num2str(i),'-OSI',];
        columnNames_TA{cut_body_num+(i-1)*3+3} =  ['W',num2str(i),'-RRT',];
    end
    All_wall_results = [time.',wall_results];
    All_wall_results = [columnNames_wall;num2cell(All_wall_results)];
end

rowNames_TA = {'Method';'Max';'Min';'Ave'};
if exist('TA_body_results', 'var') && ~exist('TA_wall_results', 'var')
    All_TA_results = [columnNames_TA;num2cell(TA_body_results)];
else
    if ~exist('TA_body_results', 'var') && exist('TA_wall_results', 'var')
        All_TA_results = [columnNames_TA;num2cell(TA_wall_results)];
    else
        if exist('TA_body_results', 'var') && exist('TA_wall_results', 'var')
            All_TA_results = [columnNames_TA;num2cell([TA_body_results,TA_wall_results])];
        else
            error('流体域和壁面计算结果均不存在')
        end
    end
end
All_TA_results = [rowNames_TA,All_TA_results];

%% 作图
if cut_body_num > 0
    figure( 'Name', 'Body-V-区域');
    m = ceil(cut_body_num/2);
    for i = 1:cut_body_num
        subplot(m,2,i);
        for j = 1:3
            plot(time,body_results(:,(i-1)*3+j))
            hold on
        end
        title(['Body区域',num2str(i)])
        h = legend('Max','Min','Ave');
    end
    
    figure( 'Name', 'Body-V-方法');
    legendEntries = {};
    m = ceil(3/2);
    for j = 1:3
        subplot(m,2,j);
        for i = 1:cut_body_num
            plot(time,body_results(:,(i-1)*3+j))
            hold on
            legendEntries{i} = ['Body区域', num2str(i)];
        end
        title(rowNames_TA{j+1})
        h = legend(legendEntries);
    end
end

if cut_wall_num > 0
    figure( 'Name', 'Wall-WSS-区域');
    m = ceil(cut_wall_num/2);
    for i = 1:cut_wall_num
        subplot(m,2,i);
        for j = 1:3
            plot(time,wall_results(:,(i-1)*3+j))
            hold on
        end
        title(['Wall区域',num2str(i)])
        h = legend('Max','Min','Ave');
    end
    
    figure( 'Name', 'Wall-WSS-方法');
    legendEntries = {};
    m = ceil(3/2);
    for j = 1:3
        subplot(m,2,j);
        for i = 1:cut_wall_num
            plot(time,wall_results(:,(i-1)*3+j))
            hold on
            legendEntries{i} = ['Wall区域', num2str(i)];
        end
        title(rowNames_TA{j+1})
        h = legend(legendEntries);
    end
end