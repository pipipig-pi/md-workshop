using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Diagnostics;
using System.IO;
using System.Reflection;
using System.Text;
using System.Windows.Forms;

[assembly: AssemblyTitle("GROMACS 动力学工坊")]
[assembly: AssemblyProduct("md-workshop")]

internal static class WorkbenchLauncher
{
    [STAThread]
    private static int Main(string[] arguments)
    {
        try
        {
            string root = AppDomain.CurrentDomain.BaseDirectory;
            string application = Path.Combine(root, "app");
            string script = Path.Combine(application, "launch.py");
            if (!File.Exists(script) || !File.Exists(Path.Combine(application, "workbench.py")))
            {
                throw new FileNotFoundException("工作台文件不完整。请把启动程序与 app、tools 文件夹放在同一目录。");
            }

            string bundledPython = Path.Combine(root, "tools", "pymol", "pythonw.exe");
            var errors = new List<string>();
            if (TryLaunch(bundledPython, application, script, arguments, false, errors))
            {
                return 0;
            }

            foreach (string name in new[] { "pythonw.exe", "pyw.exe" })
            {
                foreach (string executable in FindOnPath(name))
                {
                    if (TryLaunch(executable, application, script, arguments, name == "pyw.exe", errors))
                    {
                        return 0;
                    }
                }
            }

            string detail = errors.Count == 0 ? "" : "\n\n" + string.Join("\n", errors);
            throw new InvalidOperationException("找不到可用的 Python 3。请检查内置 Python，或安装带 Tkinter 的 Python 3。" + detail);
        }
        catch (Exception error)
        {
            MessageBox.Show(error.Message, "GROMACS 工作台启动失败", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 1;
        }
    }

    private static IEnumerable<string> FindOnPath(string name)
    {
        var checkedPaths = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        string path = Environment.GetEnvironmentVariable("PATH") ?? "";
        foreach (string entry in path.Split(Path.PathSeparator))
        {
            string directory = Environment.ExpandEnvironmentVariables(entry.Trim().Trim('"'));
            if (!Path.IsPathRooted(directory) || directory.IndexOfAny(Path.GetInvalidPathChars()) >= 0)
            {
                continue;
            }
            string executable = Path.Combine(directory, name);
            if (checkedPaths.Add(executable) && File.Exists(executable))
            {
                yield return executable;
            }
        }
    }

    private static bool TryLaunch(string executable, string application, string script,
                                  string[] arguments, bool usePythonLauncher, List<string> errors)
    {
        if (!File.Exists(executable))
        {
            return false;
        }

        var command = new StringBuilder(usePythonLauncher ? "-3 -B " : "-B ");
        command.Append(Quote(script));
        foreach (string argument in arguments)
        {
            command.Append(' ').Append(Quote(argument));
        }

        var settings = new ProcessStartInfo(executable, command.ToString())
        {
            WorkingDirectory = application,
            UseShellExecute = false,
            CreateNoWindow = true
        };

        try
        {
            using (Process child = Process.Start(settings))
            {
                return child != null;
            }
        }
        catch (Win32Exception error)
        {
            errors.Add(executable + "\n" + error.Message);
            return false;
        }
    }

    // Windows doubles backslashes before a literal quote or a closing delimiter.
    private static string Quote(string value)
    {
        var result = new StringBuilder("\"");
        int backslashes = 0;
        foreach (char character in value)
        {
            if (character == '\\')
            {
                backslashes++;
                continue;
            }

            if (character == '"')
            {
                result.Append('\\', backslashes * 2 + 1);
            }
            else
            {
                result.Append('\\', backslashes);
            }
            backslashes = 0;
            result.Append(character);
        }
        return result.Append('\\', backslashes * 2).Append('"').ToString();
    }
}