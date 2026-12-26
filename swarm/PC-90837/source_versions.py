"""Optional independent check of the versions of the web preprints.

By default this just lists the file identifiers. Use --fetch to compare with
current downloads. No network access is needed in the mathematical checks.
"""
import hashlib
from pathlib import Path
import sys
from urllib.request import Request, urlopen
from urllib.error import URLError
OPENAI="https://raw.githubusercontent.com/openai/math/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/"
VERSIONS=[
 ("C3","e75bfb353c2d3374503bbb899eb01dc21c94ed49fede6b3eb48f7ffce64527b2",OPENAI+"The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026/massive-continuum-o3.pdf"),
 ("C4","e87f407df77777cadabcce10347533a68e7744be365ecd40c9602acc1129baac",OPENAI+"Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/paper.pdf"),
 ("O","989f14096403897c693467f4007eb8997899648fd50029d5bee50ca9f8471ba6",OPENAI+"The-periodic-spin-one-Haldane-gap-September-24-2026/paper.pdf"),
 ("Y","a7a9c267d82b4cecdd988272b115ba93175afdd973b94617763433fd341ba184","https://raw.githubusercontent.com/yuand17/Computer-Assisted-Proof-of-Spin-2-Haldane-Conjecture/060ed850fb1cf0687dbc50a6eb8571140ea6b46d/paper/spin2-en.pdf"),
 ("W","83e5c645030e080cd1e22e9a82f9ef5fde0cff0aa05b5e251db824098eeea274","https://raw.githubusercontent.com/LionSR/CertifiedGaps/f298aab9bc1df0f7e09c70f2e76cef1e2d385b0b/supplementary/general-spin/general-spin-gap.pdf"),
 ("T","32b3d3610ba1c35bc49c7f7426e7bc90b3f67788eec079782367bf2302036eb4","https://haltasaki.github.io/writings/AI/OpenAI_Haldane_CT.pdf"),
 ("DG","1d19049744497ac0ff02344d10d37b809f8f638193c665ff9619c69b760c37a9","https://raw.githubusercontent.com/bauerscr/nlsm/e8c60a558511f29101acd4f5fd1baaa4c28f3a97/o3decay.tex")
]
if __name__=="__main__":
    failure=False
    for label,h,url in VERSIONS:
        print(label,h,url,flush=True)
        if "--fetch" in sys.argv:
            try:
                with urlopen(Request(url,headers={"User-Agent":"version-check"}),timeout=30) as r:
                    digest=hashlib.sha256(r.read()).hexdigest()
                print("match" if digest==h else "changed "+digest)
                failure|=digest!=h
            except (URLError,OSError) as ex:
                print("could not retrieve",ex)
                failure=True
    sys.exit(1 if failure else 0)

