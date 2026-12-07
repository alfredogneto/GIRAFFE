#pragma once
//////////////////////////////////////////////////////////////////////////////
// Platform.h
// Single place for operating-system specific code.
// On Windows (MSVC) it simply includes the original Microsoft headers,
//
// On Linux and macOS it provides equivalents of the Microsoft-only
// functions used by Giraffe: _mkdir, _itoa, _copysign, _setmaxstdio, _spawnl.
//////////////////////////////////////////////////////////////////////////////

#ifdef _WIN32
	#include <direct.h>		//_mkdir
	#include <process.h>	//_spawnl
	#include <stdlib.h>		//_itoa
	#include <stdio.h>		//_setmaxstdio
	#include <float.h>		//_copysign
#else
	#include <cstdio>
	#include <cmath>
	#include <sys/stat.h>		//mkdir
	#include <sys/types.h>
	#include <sys/resource.h>	//setrlimit
	#include <sys/wait.h>		//waitpid
	#include <spawn.h>			//posix_spawn
	extern char **environ;

	//Creates a folder (same use as _mkdir on Windows)
	inline int _mkdir(const char* path)
	{
		return mkdir(path, 0755);
	}

	//Converts an integer to text (only base 10 is used in Giraffe)
	inline char* _itoa(int value, char* str, int /*base*/)
	{
		sprintf(str, "%d", value);
		return str;
	}

	//Magnitude of a with the sign of b
	inline double _copysign(double a, double b)
	{
		return std::copysign(a, b);
	}

	//Raises the limit of simultaneously open files (same use as _setmaxstdio on Windows)
	inline int _setmaxstdio(int new_max)
	{
		struct rlimit lim;
		if (getrlimit(RLIMIT_NOFILE, &lim) != 0)
			return -1;
		rlim_t wanted = (rlim_t)new_max;
		if (lim.rlim_max != RLIM_INFINITY && wanted > lim.rlim_max)
			wanted = lim.rlim_max;
		if (wanted > lim.rlim_cur)
		{
			lim.rlim_cur = wanted;
			if (setrlimit(RLIMIT_NOFILE, &lim) != 0)
				return -1;
		}
		return (int)wanted;
	}

	//Runs an external program and waits for it to finish (same use as _spawnl(P_WAIT, ...))
	inline int RunProgramAndWait(const char* program, const char* arg0)
	{
		char* argv[] = { (char*)arg0, NULL };
		pid_t pid;
		if (posix_spawn(&pid, program, NULL, NULL, argv, environ) != 0)
			return -1;
		int status = 0;
		waitpid(pid, &status, 0);
		return status;
	}
#endif

#ifdef _WIN32
	//Runs an external program and waits for it to finish
	inline int RunProgramAndWait(const char* program, const char* arg0)
	{
		return (int)_spawnl(P_WAIT, program, arg0, NULL);
	}
	//Keeps the console window open when Giraffe is started by double-click
	inline void PauseConsole()
	{
		system("pause");
	}
#else
	//On Linux/macOS Giraffe runs inside a terminal that stays open: no pause needed
	inline void PauseConsole()
	{
	}
#endif

//Memory-leak detection of Visual Studio (Debug builds only).
//_CRTDBG_MAP_ALLOC is intentionally not defined here: it turns free/malloc into macros,
//which breaks std::free in libraries such as Eigen when this header is included first.
#if defined(_MSC_VER) && defined(_DEBUG)
	#include <crtdbg.h>
	#define DBG_NEW new ( _NORMAL_BLOCK , __FILE__ , __LINE__ )
#else
	#define DBG_NEW new
#endif
