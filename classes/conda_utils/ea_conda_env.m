classdef ea_conda_env

    properties
        name;
        yml;
        path;
        python;
    end

    properties (Dependent)
        is_created;
        installed_version;
        latest_version;
    end

    properties (Access = private, Constant)
        mamba_path = ea_conda.mamba_path;
    end

    methods

        function obj = ea_conda_env(ymlname)
            ymlname = erase(ymlname, '.yml');
            envDir = fullfile(fileparts(mfilename('fullpath')), 'environments');
            directFile = fullfile(envDir, [char(ymlname), '.yml']);
            if isfile(directFile)
                obj.yml = directFile;
            else
                ymlList = dir(fullfile(envDir, '*.yml'));
                idx = find(strcmpi({ymlList.name}, [char(ymlname), '.yml']), 1);
                if ~isempty(idx)
                    obj.yml = fullfile(envDir, ymlList(idx).name);
                else
                    ea_cprintf('CmdWinErrors', 'Environment yml file doesn''t exist!\n');
                    obj.yml = [];
                    return;
                end
            end
            fileID = fopen(obj.yml);
            obj.name = regexp(fgetl(fileID), '(?<=name:\s+).*', 'match', 'once');
            fclose(fileID);
            obj.path = fullfile(ea_conda.install_path, 'envs', obj.name);
            if isunix
                obj.python = fullfile(obj.path, 'bin', 'python');
            else
                obj.python = fullfile(obj.path, 'python.exe');
            end
        end

        function b = get.is_created(obj)
            b = isfile(obj.python);
        end

        function ver = get.installed_version(obj)
            try
                state = loadjson(fullfile(obj.path, 'conda-meta', 'state'));
                ver = num2str(state.env_vars.env_version);
            catch
                ver = '';
            end
        end

        function ver = get.latest_version(obj)
            yaml = readyaml(obj.yml);
            try
                ver = num2str(yaml.variables.env_version);
            catch
                ver = '';
                ea_cprintf('CmdWinWarnings', 'Missing version tag in env yaml definition.\n');
            end
        end

        function up_to_date = is_up_to_date(obj)
            up_to_date = strcmp(obj.installed_version, obj.latest_version);
        end

        function force_create(obj)
            obj.remove;
            obj.create;
        end

        function update(obj)
            obj.force_create;
        end

        function remove(obj)
            if ~isfolder(obj.path)
                return;
            end
            if isfile(obj.mamba_path)
                system([obj.mamba_path ' env remove --yes --name ' obj.name]);
            else
                ea_cprintf('CmdWinWarnings', 'Missing mamba binary! Deleting %s env folder directly.\n', obj.name);
            end
            ea_delete(obj.path);
        end

        function create(obj)
            if isfolder(obj.path)
                ea_cprintf('CmdWinErrors', 'Conda env installation folder already exists!\nConsider using ''update''.\n');
                return;
            end

            if ~isfile(obj.mamba_path)
                ea_cprintf('CmdWinWarnings', 'Conda installation not found! Installing now...\n');
                ea_conda.install;
            end

            disp(['Creating environment ' obj.name '...'])

            % Check if 'mamba env create' supports --yes (mamba >= 2.x)
            [helpStatus, helpOut] = system([obj.mamba_path ' env create --help']);
            if helpStatus == 0 && ~isempty(regexp(helpOut, '(^|[\s,])--yes([\s,]|$)', 'once'))
                createCmd = [obj.mamba_path ' env create --yes --file ' ea_path_helper(obj.yml)];
            else
                createCmd = [obj.mamba_path ' env create --file ' ea_path_helper(obj.yml)];
            end

            status = system(createCmd);

            if status
                ea_delete(obj.path);
                ea_cprintf('CmdWinErrors', 'Failed to create environment %s! Please check the log above.\n', obj.name);
            else
                system([obj.mamba_path ' clean -tpyq']);
                if isempty(obj.installed_version)
                    stateFile = fullfile(obj.path, 'conda-meta', 'state');
                    if isfile(stateFile)
                        state = loadjson(stateFile);
                    end
                    state.env_vars.env_version = str2double(obj.latest_version);
                    savejson('', state, stateFile);
                end
            end
        end

        function run_script(obj, script_path)
            obj.system(['python ' script_path])
        end

        function varargout = system(obj, command)
            if ~obj.is_created
                error(['Create python environment ' obj.name ' from Lead-DBS menu to use this function']);
            end

            pathEnv = getenv('PATH');
            prevUnbuf = getenv('PYTHONUNBUFFERED');
            cleanupEnv = onCleanup(@() ea_conda_env.restore_env(pathEnv, prevUnbuf));

            if isunix
                setenv('PATH', [fullfile(obj.path, 'bin') ':' getenv('PATH')]);
            else
                setenv('PATH', [obj.path ';' fullfile(obj.path, 'Scripts') ';' getenv('PATH')]);
            end
            setenv('PYTHONUNBUFFERED', '1');

            if nargout <= 1
                varargout{1} = system(command);
            else
                [varargout{1}, varargout{2}] = system(command);
                varargout{2} = strip(varargout{2});
            end
        end
    end

    methods (Access = private, Static)
        function restore_env(pathEnv, prevUnbuf)
            setenv('PATH', pathEnv);
            setenv('PYTHONUNBUFFERED', prevUnbuf);
        end
    end
end
