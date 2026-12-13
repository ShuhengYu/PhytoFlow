targets={
  "5654bae1fb133a85dc100244e5d2976f863540518db81c7fab2a5fff877d1800": "share/icons/hicolor/128x128/apps/CMakeSetup.png",
  "5cd4e910a9c098f73ca24e662e66eda3222142e9981e63b14f4c5ffb98614de2": "share/icons/hicolor/128x128/apps/google-chrome.png",
  "6c787c10d4a90f68f2dbab0764c56a82ad3ee06cb2c2cbfc0547365f2aa75668": "share/icons/hicolor/128x128/apps/microsoft-edge.png",
  "96839afd52d6af5041d1fddb5521f3054e4a0b6932bdf0cb3678c63fbd402b20": "share/icons/hicolor/16x16/apps/google-chrome.png",
  "87e2ac4d6f659d6c881a170942143244d5650831152adddce4a4882b85ee4210": "share/icons/hicolor/16x16/apps/microsoft-edge.png",
  "b1aaaefef4e68d7de0712dfad70ed42688ae5a451659ab05e36fc817ba812991": "share/icons/hicolor/24x24/apps/google-chrome.png",
  "2d4b37923a341e7647286a10d19ecb2d736da71b3664665eefab121bc5382eb7": "share/icons/hicolor/24x24/apps/microsoft-edge.png",
  "e2e575b9d88afb081caf9276886854adb60b605da713ecef805f621f8b4f0767": "share/icons/hicolor/256x256/apps/google-chrome.png",
  "e387d8ead2ee578b87069d37661b8d6a17649738300f172309a5f77310facd12": "share/icons/hicolor/256x256/apps/microsoft-edge.png",
  "065116ad1a2e8726d9908d43530c7358398303b9b98e24a83e292c517e81da79": "share/icons/hicolor/32x32/apps/CMakeSetup.png",
  "b24d87caac62cb3be35b9914c8d6c486ca8308fb8bad7a4f6c5ca4ce117603c5": "share/icons/hicolor/32x32/apps/google-chrome.png",
  "40890b65c25767afc08fbc7a71236895eca9df03435d52fe32bebd9a8d0db23e": "share/icons/hicolor/32x32/apps/microsoft-edge.png",
  "1f71b06b7f158169d097f2f14a2d12680a9d15e98790989089ec33d9e989aa45": "share/icons/hicolor/48x48/apps/google-chrome.png",
  "2e32178d3c77474a92003435449512bab534b6047d1e3ebec3498a7746a29d97": "share/icons/hicolor/48x48/apps/microsoft-edge.png",
  "1e26b872075f1bff5a84dc4d498f4756ec8ac5d7cefa3ebaeea7c75f54cf114c": "share/icons/hicolor/64x64/apps/google-chrome.png",
  "7fd088fb9382c9e6ad0264acf600af5f8410698b3ae34f3d3f29d39d94d75863": "share/icons/hicolor/64x64/apps/microsoft-edge.png"
}
from pathlib import Path
import os,hashlib,json
out=Path(__file__).parent/'verified'
out.mkdir(exist_ok=True)
match={}
for base in ['/usr/local/share/icons','/usr/share/icons','/opt/google/chrome','/opt/microsoft/msedge','/usr/local/share/cmake-3.31']:
 for f in Path(base).rglob('*.png'):
  if f.is_file() and f.stat().st_size<500000:
   h=hashlib.sha256(f.read_bytes()).hexdigest()
   if h in targets:match[h]=dict(payload=targets[h],path=str(f))
print('Legacy data traced',len(match),len(targets))
(out/'trace.json').write_text(json.dumps(dict(image=os.getenv('ImageVersion'),matched=match),indent=2))
