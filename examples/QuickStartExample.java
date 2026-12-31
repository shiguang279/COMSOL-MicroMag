import com.micromag.MicroMagNetwork;
import com.micromag.FerritePolder;
import com.micromag.JarInfo;
import com.micromag.JarSelfTest;
import com.micromag.MultiportSynthesis;
import com.micromag.SpinWaveDispersion;

public class QuickStartExample {
    public static void main(String[] args) {
        System.out.println("Bundle version: " + JarInfo.version());
        System.out.println("Registered physics IDs count: " + JarInfo.physicsInterfaceIds().length);

        // 1. Kittel resonance frequency (in-plane magnetic film)
        double ms = 1.3926e5;
        double h0 = 2.0e5;
        double gamma = 2.21e5;
        double fKittelHz = SpinWaveDispersion.kittelInPlaneHz(h0, ms, gamma);
        System.out.printf("Kittel in-plane resonance f = %.4f GHz%n", fKittelHz / 1e9);

        // 2. Linearized gyromagnetic relative permeability tensor at 6.0 GHz
        double[] m0 = {0.0, 0.0, 1.0};
        double[] hb = {0.0, 0.0, h0};
        double[] eK = {0.0, 0.0, 1.0};
        double[][] mur = FerritePolder.murTensorAtFreq(6.0e9, ms, gamma, 0.02, m0, hb, eK, 0.0);
        System.out.printf("mur[0][0] = %.6f%+.6fi%n", mur[0][0], mur[1][0]);

        // 3. Chebyshev low-pass prototype g values (order 5, 0.5 dB ripple)
        double[] g = MultiportSynthesis.chebyshevLowpassG(5, 0.5);
        System.out.printf("Chebyshev g count = %d, g1 = %.4f%n", g.length, g[1]);

        // 4. S-parameter magnitude in dB helper
        double[] re = {0.1, 0.9};
        double[] im = {0.0, 0.0};
        double[] db = MicroMagNetwork.magDb(re, im, true);
        System.out.printf("magDb sample = %.3f dB%n", db[0]);

        // 5. Full built-in 19-check self test
        String self = JarSelfTest.runAll();
        System.out.println("SelfTest summary: " + self);
        if (!self.startsWith("JAR_SELF_TEST_PASS") || !self.contains("checks=19")) {
            throw new IllegalStateException("Self test failed");
        }
        System.out.println("QUICKSTART_EXAMPLE_OK");
    }
}
