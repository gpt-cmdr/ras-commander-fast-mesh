// netpow: evaluates .NET Framework Math.Pow for fast-mesh's legacy_701 mesher.
//
// HEC-RAS 7.0.1 takes squares and square roots with Math.Pow(x, 2) and
// Math.Pow(s, 0.5). .NET Framework forwards Math.Pow to the C runtime's pow,
// whose x86 and x64 builds round differently from x * x and sqrt (and from
// each other) for about 0.2% of arguments. fast-mesh computes the correctly
// rounded value itself and asks this helper only for arguments that lie
// within a few hundredths of an ulp of a rounding midpoint.
//
// Build (.NET Framework 4.x compiler that ships with Windows):
//   csc /nologo /optimize /platform:x86 /out:netpow32.exe NetPow.cs
//   csc /nologo /optimize /platform:x64 /out:netpow64.exe NetPow.cs
//
// Protocol on stdin/stdout, little-endian: each request is one byte, 2 for
// Math.Pow(x, 2) or 5 for Math.Pow(x, 0.5), then the 8-byte double x. Each
// reply is the 8-byte result. End of input ends the process.
//
// Option --pc64 sets the x87 precision control to 64 bits first, the state
// in which HEC-RAS 7.0.1's 32-bit Ras.exe meshes on its main thread. The x64
// build has no x87 state and ignores it.
using System;
using System.IO;
using System.Runtime.InteropServices;

static class NetPow
{
    [DllImport("msvcrt.dll", CallingConvention = CallingConvention.Cdecl)]
    static extern uint _controlfp(uint value, uint mask);

    static int Main(string[] args)
    {
        if (Array.IndexOf(args, "--pc64") >= 0 && !Environment.Is64BitProcess)
            _controlfp(0, 0x30000);
        if (Array.IndexOf(args, "--info") >= 0)
        {
            Console.WriteLine("clr " + Environment.Version + " x64=" + Environment.Is64BitProcess);
            return 0;
        }
        Stream input = Console.OpenStandardInput();
        Stream output = Console.OpenStandardOutput();
        byte[] req = new byte[9];
        while (true)
        {
            int got = 0;
            while (got < 9)
            {
                int n = input.Read(req, got, 9 - got);
                if (n <= 0)
                    return got == 0 ? 0 : 2;
                got += n;
            }
            double x = BitConverter.ToDouble(req, 1);
            double r;
            if (req[0] == 2)
                r = Math.Pow(x, 2.0);
            else if (req[0] == 5)
                r = Math.Pow(x, 0.5);
            else
                return 3;
            output.Write(BitConverter.GetBytes(r), 0, 8);
            output.Flush();
        }
    }
}
