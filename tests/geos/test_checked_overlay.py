"""Overlays are checked by their area identity and redone on a fine grid (BG-225).

GEOS 3.12.1, the system library of Ubuntu 24.04, returns an empty polygon for the
difference of the two valid polygons below, which touch along an edge, and reports no
error; 3.11, 3.13 and 3.14 return the right one. ``solid_regions`` lost a wall's region
that way: the emptied piece went to a neighbour, so the areas still added up.
"""

from __future__ import annotations

import pytest

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.geos import lib
from implicit_geometry_kernel.geos import loads
from implicit_geometry_kernel.mesh.solid.section import section_solid_mesh
from implicit_geometry_kernel.provenance import capture_events

#: a leading-edge skin piece (two parts) and the spar cap beside it, as the regions met them
SKIN = bytes.fromhex(
    "0106000000020000000103000000010000005e000000db1a33424246d1bf6beece7234cf693f48e17a14ae47d1bfc9dfeaff"
    "77250c3f3af101668216d1bf7c4a746e95680b3f3af101668216d1bfbe55746e95680b3f40e3f2222a15d1bfcf56d665186f"
    "683f3d2b41d82111d1bff876d38fa032783f2515febe690ad1bffa617eef6810823fe6eaf59a0201d1bf5d658182f5fb873f"
    "665e49c6ebf4d0bf93a9a2c53bd98d3f5a64fb2f23e6d0bf079661e509d5913fdfe539fda6d4d0bfe7b867883cb7943f0269"
    "b60f75c0d0bf8e35135b6e93973f00e41d558ba9d0bf54cd55da5d699a3f4d9196a2e78fd0bf6fd8410f15399d3f1a5cd984"
    "8873d0bfcc41285e2501a03fbf369dd36c54d0bfd7aa69976762a13f7afca8449432d0bff6ac343c24c0a23f10c8ec0bff0d"
    "d0bfe98dc3f72f1aa43f0709626d5ccdcfbf0e8207a45870a53fcbb596f14679cfbfb7335c0e68c2a63f5ee3ad92c21fcfbf"
    "9de08af12610a83ffa523b58d5c0cebf0abb47ef5859a93fd2d473a4865ccebfa7f6172ac69daa3f4a9449e7def2cdbf5e7f"
    "04412fddab3ffa652b8ee783cdbf2d29995c5c17ad3f1ad6b202ab0fcdbfb3a711910e4cae3ff8a5e5823496ccbf8b627881"
    "0e7baf3fdaf8710f9017ccbfbf6404300f52b03f6c62a64fca93cbbfe0f8d28284e3b03fa45891b7f00acbbf46128eb9c971"
    "b13fc8cb4837117dcabf099c73eac4fcb13fc2c567673aeac9bfa73d99585a84b23fae29f35c7b52c9bf7bc4d55a7108b33f"
    "8ab3ccbce3b5c8bfcc92eaf6ef88b33ff41e27a18314c8bf208e9017bf05b43fae8eeba56b6ec7bf9077e9a7c67eb43f8ee2"
    "36d5acc3c6bf919f5464f1f3b43f156c24b35814c6bfc283db4b2965b53f840c2b2a8160c5bf0084c4195bd2b53fecca719b"
    "38a8c4bf160a141a733bb63f2deea7c691ebc3bfa281432760a0b63fe65534e09f2ac3bfe1a342151101b73fb0ec14757665"
    "c2bf00d271fa765db73f8d049e83299cc1bf6fd5576383b5b73f4fdbe15fcdcec0bfb36abcc32909b83fc45bb692edfabfbf"
    "66fa137f5e58b83f625655aa7550bebfb28ad88e17a3b83f6ec921f85d9ebcbf1ab622394ce9b83f0b662fc36d97bbbf2fbc"
    "c1d76510b93fac37c0e458b4bbbf840ec40fded2b93fac4755b485bcbcbf2d848f5c95abb93f74396c1a1f71bebf93edf4e9"
    "f864b93fa0deef92150fc0bf59f10430cc19b93f1a7453bfbfe1c0bf6bba0ff816cab83fcec7da4779b0c1bf4d36d645e275"
    "b83ff76f8bc52d7bc2bf33cff898381db83ffa26fa36c941c3bf195e304b25c0b73fe93d44023804c4bf6183437cb55eb73f"
    "4cd7fef666c2c4bf091b17a7f6f8b63f38b91b50437cc5bfd76c6060f88eb63fce86c3b5ba31c6bf04fec712ca20b63f7432"
    "253fbbe2c6bff4f310877daeb53ff27a3a74338fc7bf11ae90e72338b53fc646814f1237c8bf9ca892e1d0bdb43f4fb2a93f"
    "47dac8bfc56b1028973fb43f0fa63829c278c9bf4ad931fa8bbdb33f03cc1e687312cabf3715674cc337b33fb4bb43d14ba7"
    "cabf95ba30a353aeb23f0c3605b43c37cbbfc04e36da5121b23f354baadb37c2cbbf257c1678d590b13fba45ca902f48ccbf"
    "089491d2f3fcb03f9b37a79a16c9ccbf6a3f654cc565b03f0e077c40e044cdbf918f0002be96af3f10dabd4a80bbcdbff450"
    "a7d1b35bae3fdbc05004eb2ccebf9a00d76e961aad3f0d81af3b1599cebf35a3700b97d3ab3f11640644f4ffcebf1988c807"
    "df86aa3f0bed40f67d61cfbfe460b1dd9e34a93f8e5b0ab2a8bdcfbfba754fd8fedca73ff37060af350ad0bff9adb89c2c80"
    "a63f66bb2db6de32d0bffe6acc79501ea53f0816216acb58d0bf61df24ad93b7a33f4e7a0c0df87bd0bf34f206f01c4ca23f"
    "06633e26619cd0bff93ba19d10dca03f8081d98203bad0bfbae241be2dcf9e3f798e2536dcd4d0bf37019c9f94dd9b3fce2e"
    "d999e8ecd0bfd0595a58ace3983fa2e45c4e2602d1bf39f661f08de1953f6a06073b9314d1bf58905830a8d7923feab5508e"
    "2d24d1bfa96d0bb8f58b8f3fe6d103bef330d1bf835eb5399f59893f0dde6187e43ad1bfca01af076917833f36dd43effe41"
    "d1bff1abd61c1392793fdb1a33424246d1bf6beece7234cf693f010300000001000000040000003208ac1c5a64bbbf283768"
    "a8f005b73fb3e15714504abbbfa1e010edcf09b73f3208ac1c5a64bbbf0e050157ebb8b73f3208ac1c5a64bbbf283768a8f0"
    "05b73f"
)
CAP = bytes.fromhex(
    "010300000001000000490000009e3bc01ad2e4babf75f39726f52ab93fdccef753e3a5bbbfdb0360673f0eb93f3208ac1c5a"
    "64bbbfcae9cc3ffe17b93f3208ac1c5a64bbbf283768a8f005b73ffee18e9be79ababf0bf4dc6ae523b73f90532a0465e0b8"
    "bf2a6a27a82060b73f6a618a879a1eb7bfa8e0e111df97b73f5abeeb0db755b5bf8b275cdb1bcbb73f44e82912ea85b3bf6d"
    "7c63a5d3f9b73f928689ad63afb1bf5ed265c40424b83f34f2acf2a8a4afbf73ca87e5ae49b83fb09d526edbddabbfad6729"
    "78d36ab83fa84e1d38c20aa8bf4039a5167587b83f245704e1c12ba4bfaba2ac35989fb83fa01d4a414041a0bf83ebe45342"
    "b3b83f68a4d78a479798bf1f2a65967ac2b83fa0462f3da89690bf74d6446749cdb83fe0ae82bbe70281bf4a5c5d91b8d3b8"
    "3f00fc62ff5e1f36bf0a2bae14d3d5b83f80364597978d7f3f29562042a5d3b83f70f2481e6031903f993249793ccdb83fa0"
    "e315809890983f1dc44489a7c2b83f90759ba51a80a03f61ae4de4f5b3b83f58d570bfadbfa43faa4a258238a1b83fa8404d"
    "b39606a93f1139e1fc808ab83f786ad2b76654ad3f0d3b7cdbe16fb83fb408a53557d4b03f419054b66e51b83f701866817e"
    "01b33fdd5653083c2fb83fdc6786e57031b53fb2e40d9c5e09b83f14b6ddbcf563b73f4462867cecdfb73fd083e6f3d398b9"
    "3f56471bdffbb2b73ff48b9281d2cfbb3f47e119c9a382b73f30dfb424b808be3f786478affb4eb73f0c21e2a0a521c03f89"
    "b890b91b18b73f44c78a13a93fc13f0f12b1151cdeb63fa638028d495ec23f0e9bb39b15a1b63f088ded246a7dc33fc0abe1"
    "342161b63fd0f753e3a59bc43fd1025695a41eb63fd0f753e3a59bc43f0923c67d742eb83f120a1235c4bbc43fba6f9398fe"
    "26b83fc6817e330b9bc33fcbef623e0f6ab83fb4576e87ab7ac23ff21b85b74aaab83f7ac3b6d6c15ac13fbccd474997e7b8"
    "3f8244d4b66a3bc03fd01894cedb21b93f38e307608539be3fc23a202eff58b93f7031057accfdbb3f35bf13f4e88cb93f10"
    "3e718ee3c3b93fd02d6dad80bdb93f08b3c936038cb73fcd7af58faeeab93f344184d86356b53fd45db4395b14ba3f589f2f"
    "b33d23b33fda870415703aba3fa4937bbbc8f2b03f550241abd65cba3fe81c7641798aad3fb8df7ebe797bba3f204573c1a1"
    "35a93f07c75f5a4496ba3f78e2991e79e7a43f64bef15f22adba3f8854bfdd6ca0a03f03ce2db900c0ba3f009c6b0ed4c198"
    "3fbbdf6535cdceba3fb0133278b952903f4208ec3876d9ba3f401b470983d17f3fcae2e4a3ebdfba3f002c1b4c311836bfd6"
    "1d2fed1de2ba3fe01a707f6f2581bf3aea10effedfba3fd08b056ed2b990bf60fd478581d9ba3f3049c0f6e0cc98bff1bfbc"
    "ce99ceba3f548140b58a65a0bf17aa74103dbfba3ff8f952ecd159a4bf872c6ae061abba3f00c2c945e142a8bfb1659c0900"
    "93ba3f70506cdb5420acbf10f332ea1076ba3f8c768bf3c9f1afbf5a9899d68e54ba3f046e997f6fdbb1bf46fa28ea752eba"
    "3ff898d5c799b7b3bffc1f0052c303ba3fde85153d348db5bfa6a5cee675d4b93ff01b53e40f5cb7bf90b3f3bc8da0b93f28"
    "ae8768fe23b9bfc189ce7f0c68b93f9e3bc01ad2e4babf75f39726f52ab93f"
)
#: the skin's two parts: its own material, and a sliver of 5.4e-7 m2 that lies in the cap
SKIN_AREA, IN_CAP = 6.093178737681770e-04, 5.425505822491405e-07

#: a trailing-edge skin piece of a box spar with a pinched edge, and the spar cap beside it (BG-235)
SKIN_BG235 = bytes.fromhex(
    "010300000001000000a00000007abd6aff5d16c73f1b08eb51eeaebb3f9978c812e90fc73f432ba8436eb0bb3f77357fce91"
    "04c73f315ec5ac22edba3f7c29639bcd0ac73fc7addcffafebba3f2e5d3012eb4bc83f116b76351f9eba3f4efc7eb02b8dc9"
    "3fa8aeebd7a14dba3fdea655976fceca3f6bf1127954fab93f9a0e33e7960fcc3feac02a4054a4b93f8a3d35c28150cd3f8f"
    "1431d2bd4bb93fee32c3551091ce3f3a06b739aef0b83f46c428d622d1cf3f7003b9294293b83f7bae26c24c88d03fce0a91"
    "829633b83fe9943a5aaa27d13fc4bdb5b5c7d1b73fdb4d61659ac6d13ff597e47ef26db73fb150b4200d65d23f45fb08f132"
    "08b73f37128ad8f202d33f493c8455a5a0b63f4d3b8ee43ba0d33f96b7a7866537b63f219ba1aed83cd43fd90a963b8fccb5"
    "3fb336d1b1b9d8d43f631b30f13d60b53f39e2677acf73d53f889673f68cf2b43f5b6139ac0a0ed63f3953362b9783b43f09"
    "495dfe5ba7d63fc2352e8e7713b43f85007940b43fd73f9aaec36548a2b33f953a2c5c04d7d73f2069e42c2430b33f8da5f3"
    "543d6dd83f2d149bc024bdb23fdd6a574a5002d93facfbb3206449b23fdf41d0792e96d93f7fc394b1fbd4b13f05617f3fc9"
    "28da3fbfbdcc060560b13f53e85a1812bada3f6a71471599eab03fcd82f9a2fa49db3fa135900dd174b03f3f4799a174d8db"
    "3f9b8ddb038bfdaf3f75073dfb7165dc3ff3f409981e11af3fcfd1febbe4f0dc3ff06991628d24ae3f49d6be18bf7add3f08"
    "3e00510838ad3ff3e53470f302de3f4a80b073bf4bac3fc5933c487489de3f5a9f1d7be35fab3fdf64cc54340edf3f2df2d3"
    "b6a374aa3f2b609c752691df3f7250fa91308aa93fbcda77dc1e09e03f476cfaf9b8a0a83fae5188aeb648e03fa2a3a5086d"
    "b8a73f64e3eb665487e03f25305a8d7bd1a63f7e8d69d6f1c4e03ff04090f313eca53fce5f91e78801e13f37b9e60b6508a5"
    "3fe240b29c133de13f845e22629e26a43f106ed8148c77e13fe966441cee46a33f3e06038aecb0e13f33ad32b68369a23f6a"
    "30b5502fe9e13f2d107c3d8d8ea13f5c17b6db4e20e23f6688f69039b6a03f54bcc4ba4556e23f2ac67e6a6dc19f3fb00b77"
    "990e8be23fdbcb5cf2661c9e3f80d3a341a4bee23ff0d5c0a0ba7d9c3f5e61bd9c01f1e23fd71655d9c4e59a3f70a6bbb321"
    "22e33f3d17fde2df54993fd099f3acff51e33fd0cf9fa367cb973f125909cf9680e33fac4ff8abb449963f26787082e2ade3"
    "3f464b190121d0943f04476a50ded9e33f9b3a1d02045f933f1a81c1e18504e43f49fa2e3cb6f6913fea44ca01d52de43f15"
    "cdb0998c97903f3a393d9ec755e43fe707ab65ba838e3fb40ad1c7597ce43f20c3e415f5eb8b3f209bf5b087a1e43f01f839"
    "557068893fb29a6fae4dc5e43fdc94d2e9caf9863feaa48a3aa8e7e43f76795edfa3a0843feaf5f2f49308e53ff17a562f93"
    "5d823f1ae3269d0d28e53fc315c2a23131803f46e4a9181246e53f987f75c61a387c3f981c66749e62e53ff97fc3386a3d78"
    "3f1e0871dfaf7de53f7f96cc885d73743f3ce71eaf4397e53f11ccfce1fbda703f308cb56057afe53f85fcb81776ea6a3f1a"
    "e31c92e8c5e53fa29fdb121b86643f2ac7c50df5dae53f0fbd84d137155d3ff0894fc07aeee53f18eccd355ff3513f645c27"
    "b97700e63f7c4b60e3c5a63e3f06eefd76d40de63f0000000000000000646666666666e63f00000000000000006666666666"
    "66e63f00001107f8dd913c0c31e9469c65e63fe013c864085ffd3eb44764fc3d63e63f31dcfbdf4e5e1d3f62d6adc24b5fe6"
    "3f432003bcf982303fc09679fdc559e63f0a7b438bc5553d3ff8f84e38ad52e63fd4da9b2003e6463f965e7b26024ae63f5b"
    "17ca5f4478503f426800a3c53fe63f1b5208a3bf63563f94587eb0f833e63f4049b519d0335d3fba8d1a799c26e63f212f48"
    "dc3473623fbe14624eb217e63fc63fdaa0bbbc663f265928a93b07e63fdbe2453a38756b3f4ef461293af5e53f9cfbab40ad"
    "4d703f26a0fb95afe1e53fd3ba9970d516733f5a51addc9dcce53fa27e61ae5315763f547dc91107b6e53fb44733344c4879"
    "3fe6900870ed9de53f8e4baa8ce3ae7c3fde9c50585384e53f9a56bb9d1324803fee3d79513b69e53fd40697609009823ffa"
    "c50b08a84ce53ff7abd1446407843f0aadff4d9c2ee53f535bca2e091d863f7c50731a1b0fe53faaf95d17f049883fa60761"
    "8927eee43f1c00e4a78a8d8a3f229550dbc4cbe43f3cc75c0240e78c3f9cfc0475f6a7e43f561a30cc77568f3f3ec526dfbf"
    "82e43fc456235949ed903f24b1eac5245ce43fd95145e57839923fb8f2b4f82834e43fc5da06e8768f933f06e9b869d00ae4"
    "3f0f27abbbf0ee943fb46c952d1fe0e33fcd3f422a9057963f38b7ed7a19b4e33f4c2da62f00c9973faeeefea9c386e33f99"
    "c35f2ce842993fba6032342258e33ff9100fa2f0c49a3f4277acb33928e33fdf8af46cbf4e9c3f3e72d8e20ef7e23feef812"
    "ebfbdf9d3f06f2f09ba6c4e23f2b83db284a789f3ff05d85d80591e23f6e593be1a78ba03f5433fcb0315ce23f4ec0651e58"
    "5ea13f6849125c2f26e23f96f0fb510834a23f9216572e04efe13f48a24ba8890ca33f4c04a699b5b6e13f1ddd6012aee7a3"
    "3fd4de9c2c497de13f462cd8a746c5a43f306e0f92c442e13f5d1ac15925a5a53f8e4678902d07e13fad3724a61a87a63fdc"
    "dd66098acae03feca3bc60f86aa73f50f5eaf8df8ce03fc73798ff8e50a83f4065fd74354ee03fd467deabaf37a93f605ae6"
    "ac900ee03f5aac7df52a20aa3f292742d1ef9bdf3fe55a5f10d209ab3f615f7a10e318df3fd0b1c2e074f4ab3f93357b0608"
    "94de3f7b036379e4dfac3f4b56eacf6b0dde3fccf05270f0cbad3f69fbc1b51b85dd3f55ca2e7669b8ae3f4145012c25fbdc"
    "3fba2e62df1ea5af3fb55458d0956fdc3f9512e74df048b03feb47d0687be2db3f591c0fe03ebfb03fcd3b6fe2e353db3f3f"
    "f51fe36235b13f4d74d84fddc3da3fb337097f43abb13f69cee8e77532da3f41125023c820b23ff39e4f04bc9fd93f4b786e"
    "a1d795b23f7d212420be0bd93fde7f5d06590ab33f659b77d68a76d83f09cd9ac0327eb33fd156e4e030e0d73f0653846d4b"
    "f1b33f459a1916bf48d73f9053230f8963b43f75c1646844b0d63f16ac1ccad1d4b43f4d9c37e4cf16d63f424151240b45b5"
    "3f8539acae707cd53fbcf598d81ab4b53f1942060436e1d43f6d4daee9e521b63fbf0b32362f45d43fd071d176518eb63ffd"
    "8741ab6ba8d33f81b1a63142f9b63f4f36e7dbfa0ad33f8b3d219c9c62b73f993fef51ec6cd23fb2b91dfd44cab73fa9e1b6"
    "a64fced13fced614791f30b83f5951a281342fd13f585598c20f94b83f4b3a9196aa8fd03fe60f77c3f9f5b83fa606a44883"
    "dfcf3f35f767bbc055b93f2afd27e6129fce3f87b66c3248b3b93f9a59b1a5235ecd3f60155941730eba3fb675c833d51ccc"
    "3f049a0f2d2567ba3f7ec25a4647dbca3ffe15a0e040bdba3f969999999999c93f5eaa9eaca910bb3fb470d8eceb57c83fe2"
    "141f5d4261bb3f7abd6aff5d16c73f1b08eb51eeaebb3f"
)
CAP_BG235 = bytes.fromhex(
    "01030000000100000048000000982fd271e1e4bdbf5cee5137780cbc3f648d7a884677bebf064bfb35b3f6bb3f648d7a8846"
    "77bebf46f4d39ea5e4b93f16f829f4f69abdbfd2045f7b6805ba3f141c835952aebbbf90e2a4977648ba3f44481ba39db9b9"
    "bfdb02d65d8486ba3fa60591bf0cbdb7bf22ec72c08cbfba3fa2106643d4b8b5bf83e9f7428cf3ba3f60e1477429adb3bf9a"
    "2b83488122bb3fe0532a2a429ab1bfc1c7cdae6b4cbb3fb80b16eea900afbfb7bd56444d71bb3f7c5517e331bfaabfe468fa"
    "1f2991bb3f201ef0a88b70a6bf3e87aa6404acbb3f68f2a21c2815a2bfa86bc759e5c1bb3f7034649df15a9bbfb4424119d4"
    "d2bb3fd07efc64e17392bf559f9223dadebb3f60e773240fec82bfee63d07e02e6bb3f0020729a8a9338bf9ff3428659e8bb"
    "3fa0516749bd8c813f03fe7409ede5bb3fe09e41531103923ff9549d02ccdebb3fd0af95a4d9529b3fc04f870207d3bb3f18"
    "96630d635aa23f299b484dafc2bb3fa0a07ae5f113a73f228c58d6d7adbb3fd8ab62769ed5ab3fc57c73439494bb3f201284"
    "ec764fb03f94f67940f976bb3f6c28bf3db2b7b23f3960aba71c55bb3f3002aca84223b53f2801164d152fbb3fb06bcfaae9"
    "91b73f9bc5495cfa04bb3f3408ba6e6803ba3f6a05c463e4d6ba3f7486c8a97f77bc3f51f1431feca4ba3f90c69415f0edbe"
    "3f513319312b6fba3f62fafc163db3c03faa986fb6bb35ba3fa2efbe076ff0c13f2ed63e91b8f8b93f2ce111de6d2ec33f8a"
    "7c3faa3cb8b93faa419994196dc43f2a62f8a56374b93f303f601952acc53f75bb633b492db93f608e1ebfb7e9c63f73d671"
    "7c8fe3b83f608e1ebfb7e9c63f250de6645ff3ba3f0ad7a3703d0ac73f78faa07cd1ebba3f40520428f3c9c53fdda3e04437"
    "36bb3facad1a8f7b89c43fc33ec5c1987dbb3ff0ba55a18649c33f983fd1ddb7c1bb3f0ce3cb1d340ac23f56e93ca67802bc"
    "3f06f3c3b4a3cbc03f21ea1135bf3fbc3f30c2470eea1bbf3f2b660d5c7079bc3f949e9a448fa2bc3f44f28fed70afbc3fe4"
    "dcf3e8752bba3f4e262d77a6e1bc3f687f219edcb6b73f4847eaf9f60fbd3f1c86d0da0145b53f9052c159493abd3fac09f8"
    "c323d6b23f4015929c8460bd3f0c4bbf31806ab03f5b2977239182bd3f484c6c85a904ac3f04e8eca057a0bd3ff8b89a45bd"
    "3ba73fc24c20b4c1b9bd3f68828f46b57aa23fe2a22422bacebd3fe038203515849b3f9317a5ae2cdfbd3ff02d86af6a2492"
    "3ffebd3dc205ebbd3f00eb6c07b3ae813f943a386b33f2bd3f0058a33b5c8c38bff0dbc35ea4f4bd3f80c498e2960e83bfb6"
    "7185dc48f2bd3f602ac3920b9792bfa409994112ebbd3f801117068b909bbf02149e51f3debd3f18f2de8e7239a2bfe1c55e"
    "16e0cdbd3ff8a568b29b9ea6bfc763720fceb7bd3fe8e6d5ee50f7aabfe4c5fe12b49cbd3fd0811f592343afbfd20571b68a"
    "7cbd3f4c0d82a9d2c0b1bf6b29f49f4b57bd3f248f2f4535d9b3bf2c405f6ef22cbd3fd043d8f783eab5bf3059b2ef7bfdbc"
    "3f7cfa6eed89f4b7bf24ac08cce6c8bc3f08d784fe12f7b9bfe43a1109338fbc3f1e0a6dbcebf1bbbf163b7c6f6250bc3f98"
    "2fd271e1e4bdbf5cee5137780cbc3f"
)

#: the two leading-edge skins of the symmetric section: the nose point that divides them lies
#: 5e-5 m off the axis, half a part in a thousand of either skin
SKINS_RTOL = 1.0e-3


def _area(wkb: bytes) -> float:
    return float(getattr(loads(wkb), "area", 0.0))


def test_the_touching_pair_gives_the_same_overlay_on_every_geos():
    assert _area(lib.difference(SKIN, CAP)) == pytest.approx(SKIN_AREA - IN_CAP, rel=1e-9)
    assert _area(lib.intersection(SKIN, CAP)) == pytest.approx(IN_CAP, rel=1e-6)


def test_a_second_touching_pair_keeps_the_skin_bg235():
    # the same fault on GEOS 3.14.1, where the pair above is right: the plain difference of
    # these two comes back empty, and a trailing-edge skin lost its material to a neighbour
    whole = _area(SKIN_BG235)
    left, shared = _area(lib.difference(SKIN_BG235, CAP_BG235)), _area(lib.intersection(SKIN_BG235, CAP_BG235))
    assert whole > 1.0e-3
    assert left == pytest.approx(whole, rel=1e-9)
    assert shared == pytest.approx(0.0, abs=1e-9 * whole)


def _wrong_on_floating(monkeypatch):
    """Make every floating-precision difference come back empty, as GEOS 3.12.1 does here."""
    real = lib._overlay

    def overlay(h, op_name, ga, gb, grid):
        if grid == 0.0 and op_name == "GEOSDifference_r":
            return lib._from_wkb(h, lib._EMPTY_POLYGON_WKB)
        return real(h, op_name, ga, gb, grid)

    monkeypatch.setattr(lib, "_overlay", overlay)
    return real


def test_a_wrong_overlay_is_redone_on_a_grid_and_recorded(monkeypatch):
    _wrong_on_floating(monkeypatch)
    with capture_events() as events:
        assert _area(lib.difference(SKIN, CAP)) == pytest.approx(SKIN_AREA - IN_CAP, rel=1e-9)
    (event,) = [e for e in events if e.where == "geos.lib"]
    assert event.kind == "clamp" and event.data["operation"] == "difference"
    # the whole piece, less whatever the intersection got wrong beside it
    assert 0.5 * SKIN_AREA < event.data["area_missed_m2"] <= SKIN_AREA
    assert 0.0 < event.data["grid_m"] < 1e-11


def test_an_overlay_that_stays_wrong_raises(monkeypatch):
    real = _wrong_on_floating(monkeypatch)
    monkeypatch.setattr(lib, "_overlay", lambda h, op, ga, gb, grid: lib._from_wkb(h, lib._EMPTY_POLYGON_WKB)
                        if op == "GEOSDifference_r" else real(h, op, ga, gb, grid))
    with pytest.raises(RuntimeError, match="misplace .* of the first operand.*BG-225"):
        lib.difference(SKIN, CAP)


def _blade() -> BladeGeometry:
    af = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.2, af, pitch_axis=0.3), Station(2.0, 0.8, af, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3,
                         trailing_edge="pinch")


def test_every_wall_of_the_cut_has_its_region_and_the_cut_meshes():
    # the cut that met the pair above: on GEOS 3.12.1 one leading-edge skin had no region
    # and the other twice its area
    cut = _blade().section_at(1.5)
    regions = {r.name: r for r in cut.solid_regions()}
    assert {run.name for run in cut.shell_graph().loop} <= set(regions)
    suction, pressure = (regions[f"skin_{side}_surface:leading_edge"].area for side in ("suction", "pressure"))
    assert suction == pytest.approx(pressure, rel=SKINS_RTOL)
    section_solid_mesh(cut, element_size=0.06, order=2, regions="walls")


def test_a_wall_left_without_a_region_raises(monkeypatch):
    import importlib

    regions = importlib.import_module("implicit_geometry_kernel.blade.solid_regions")
    real = regions.OPS.difference
    empty = regions.Polygon()

    def difference(a, b):
        # empty the suction leading-edge piece where its cap is taken out, as the fault did
        out = real(a, b)
        if 6.0e-4 < float(a.area) < 6.2e-4 and float(out.area) < float(a.area):
            return empty
        return out

    monkeypatch.setattr(regions.OPS, "difference", difference)
    with pytest.raises(ValueError, match="without a region"):
        _blade().section_at(1.5).solid_regions()


def test_a_repair_keeps_a_core_out_of_the_cap_it_wraps():
    # A core with two whiskers of no width round a cap's pocket, and a part of no area
    # closing the pocket: the shape a core met at a web foot. GEOS's default repair
    # rebuilds the polygon from its linework and fills the pocket, so the core gained
    # the cap's area; on GEOS 3.12.1 the vertices of one published section fell that way.
    from implicit_geometry_kernel.geos import MultiPolygon, Polygon
    from implicit_geometry_kernel.section.boundary import OPS, ensure_polygon

    core = MultiPolygon([Polygon([(0, 0), (2.5, 0), (2, 0), (2, 1), (3, 1), (3, 0), (3, 3), (0, 3)]),
                         Polygon([(3, 0), (3.001, 0), (2.5, 0)])])
    cap = Polygon([(2, 0), (3, 0), (3, 1), (2, 1)])
    assert not core.is_valid
    with capture_events() as events:
        mended = ensure_polygon(core)
    assert mended.is_valid
    assert mended.area == pytest.approx(core.area, rel=1e-12)
    assert OPS.intersection(mended, cap).area == pytest.approx(0.0, abs=1e-12)
    redone = [e for e in events if e.kind == "clamp" and e.where == "geos.lib"]
    assert len(redone) == 1
    assert redone[0].data["area_changed_m2"] == pytest.approx(cap.area, rel=1e-12)


def test_a_ring_that_truly_crosses_itself_keeps_the_default_repair():
    from implicit_geometry_kernel.geos import Polygon

    bow = Polygon([(0, 0), (2, 2), (2, 0), (0, 2)])
    with capture_events() as events:
        mended = loads(lib.make_valid(bow.wkb))
    assert mended.area == pytest.approx(2.0, rel=1e-12)
    assert not [e for e in events if e.kind == "clamp"]


def _solid_regions_module():
    import importlib

    return importlib.import_module("implicit_geometry_kernel.blade.solid_regions")


def test_the_regions_of_a_cut_tile_its_material():
    regions = _solid_regions_module()
    cut = _blade().section_at(1.5)
    total, shared, source = regions._tiling(cut.solid_regions(), regions._chord_polygons(cut), float(cut.scale or 1.0))
    assert sum(both for _a, _b, both in shared) <= regions.REGION_TILING_RTOL * total
    assert total == pytest.approx(source, rel=regions.REGION_TILING_RTOL)


def test_regions_that_overlap_raise(monkeypatch):
    # a core or web that keeps a strip of its neighbours: both regions count the strip
    regions = _solid_regions_module()
    real = regions.constructive_polygons

    def constructive_polygons(cut):
        polys = real(cut)
        last = list(polys)[-1]
        return {**polys, last: regions.OPS.buffer(polys[last], 1.0e-3)}

    monkeypatch.setattr(regions, "constructive_polygons", constructive_polygons)
    with pytest.raises(ValueError, match="solid regions overlap"):
        _blade().section_at(1.5).solid_regions()


def test_regions_that_lose_material_raise(monkeypatch):
    regions = _solid_regions_module()
    real = regions._despike

    def despike(geom, *args, **kwargs):
        out = real(geom, *args, **kwargs)
        return regions.OPS.buffer(out, -1.0e-4)

    monkeypatch.setattr(regions, "_despike", despike)
    with pytest.raises(ValueError, match="do not hold the section's material"):
        _blade().section_at(1.5).solid_regions()


def test_a_named_library_that_cannot_be_loaded_is_an_error(monkeypatch, tmp_path):
    monkeypatch.setenv("GEOS_LIBRARY_PATH", str(tmp_path / "libgeos_c.so.none"))
    with pytest.raises(OSError, match="GEOS_LIBRARY_PATH names"):
        lib._load_lib()


def test_the_system_library_is_looked_for_last(monkeypatch):
    monkeypatch.delenv("GEOS_LIBRARY_PATH", raising=False)
    monkeypatch.setattr(lib.ctypes.util, "find_library", lambda name: "/nowhere/libgeos_c.so")
    assert "/nowhere/libgeos_c.so" not in {str(p) for p in lib._candidate_paths()}


def _hex_polygon(*points):
    from implicit_geometry_kernel.geos import Polygon

    return Polygon([(float.fromhex(x), float.fromhex(y)) for x, y in points])


def test_a_difference_and_an_intersection_wrong_together_are_caught_by_their_inner_points():
    # A web and the corner of the core beside it, from a catalogue section: they share one
    # edge, with one end a unit in the last place apart. GEOS 3.12.1 and 3.14.1 alike give
    # the whole web as the intersection and nothing as the difference, so the two add up
    # to the web and the area identity holds. An inner point of the "shared" part is not
    # in the core.
    web = _hex_polygon(("-0x1.94589f2642e63p-4", "-0x1.cd14db11feec2p-5"), ("-0x1.94589f2642e64p-4", "0x1.dd7df8d9dfa1cp-4"),
                       ("-0x1.9c89c60fbbbb6p-4", "0x1.dd8a7e46be9a2p-4"), ("-0x1.9c89c60fbbbb5p-4", "-0x1.ca0031999d766p-5"))
    core = _hex_polygon(("-0x1.94589f2642e64p-4", "0x1.dd7df8d9dfa1cp-4"), ("-0x1.94589f2642e63p-4", "-0x1.cd14db11feec1p-5"),
                        ("-0x1.68d2ddd74b5d0p-4", "0x1.dce37f899f5a0p-4"))
    with capture_events() as events:
        shared = loads(lib.intersection(web.wkb, core.wkb))
        left = loads(lib.difference(web.wkb, core.wkb))
    assert float(getattr(shared, "area", 0.0)) == pytest.approx(0.0, abs=1e-12 * web.area)
    assert left.area == pytest.approx(web.area, rel=1e-9)
    assert all(e.kind == "clamp" and e.where == "geos.lib" for e in events)


def test_a_union_that_comes_back_short_inside_the_regions_cannot_pass_unseen(monkeypatch):
    # The unions inside ``solid_regions`` have no identity to check them by. Shorten each
    # in turn by its largest input: the end check compares the regions with the
    # chord-frame polygons, which no union of the regions made, so the two cannot be
    # short together. Either the left-over material finds its wall again and the regions
    # are the same, or the cut is refused.
    regions = _solid_regions_module()
    real = regions.unary_union
    right = {r.name: r.area for r in _blade().section_at(1.5).solid_regions()}

    sizes: list[int] = []
    monkeypatch.setattr(regions, "unary_union", lambda geoms: (sizes.append(len(list(geoms))), real(geoms))[1])
    _blade().section_at(1.5).solid_regions()
    assert len(sizes) >= 3

    refused = 0
    for k in range(len(sizes)):
        seen = [0]

        def short(geoms, k=k, seen=seen):
            geoms = list(geoms)
            seen[0] += 1
            if seen[0] - 1 == k and sum(1 for g in geoms if g.area > 0.0) >= 2:
                largest = max(range(len(geoms)), key=lambda i: geoms[i].area)
                geoms = [g for i, g in enumerate(geoms) if i != largest]
            return real(geoms)

        monkeypatch.setattr(regions, "unary_union", short)
        try:
            got = {r.name: r.area for r in _blade().section_at(1.5).solid_regions()}
        except ValueError as exc:
            assert "solid regions" in str(exc)
            refused += 1
        else:
            assert got.keys() == right.keys()
            assert all(got[name] == pytest.approx(right[name], rel=1e-9) for name in got)
    assert refused >= 1


#: a trailing skin's piece and the 4.2 mm2 of it that the cap across the hollow holds, as the regions met them
THIN_SKIN = bytes.fromhex(
    "01030000000100000023000000144505b26075d33fd8743a099848763faa7529dbc154d33f16b1011e41b3783f16c54581a3"
    "32d33f00d347ff4c367b3f29fd2a3e571ad33fe7f093d246fd7c3f5987b21ef007d33fd7538b3876876a3f3a72a9312e20d3"
    "3f864beae895fb663f2b918345a827d33f4241ce1bbfe1653f7ac9379aa02fd33f2cde1f3651b5643f5e386800510cd33fe6"
    "f7790fa90c643f2eaeb1f3f500d33f7a68b6253ad6633fdab6779dddead23f5de539cd58bc5abf57617ddac40ed33f3c6f1f"
    "a1246459bf60390ce36432d33fdeaa1d05d40f58bfb953e9918854d33f2515b8f4c7ca56bfecd5874f936dd33fcabf87c912"
    "dd55bf06b826bcb374d33f652f23916f72603fd8bccf58a778d43f70166002e5070ebfdc3fc4c03277d43f22c1fcee223e48"
    "bf8e905702f583d43f17e4c693b05047bf97adeed77b84d43f16de94ece44647bfd9d867cb7886d43fd0193b3d3ed21a3fcf"
    "02d0a0ad86d43f4584dcdbf52f373f68f1f0a0fd83d43fe21d8b97218d3a3ff92e80622876d43f11ab576186e9453f35fd31"
    "1ab766d43f6a90b53b06874f3fc566af4dab55d43fa110f3c2fe0d553fdba113ab0643d43f08707ff77ad25a3fa180c908cb"
    "2ed43f614a74df8d87603f92e25c65fa18d43f6ef53818f2e0633f0e7941e79601d43f33751b115474673fc7f2a5dca2e8d3"
    "3f5d35cb4390406b3f39aa3abb20ced33fdf0d91d176446f3fb21eec1f13b2d33fa82fe9e561bf713f21c0a2ce7c94d33f58"
    "1b7ea010f7733f144505b26075d33fd8743a099848763f"
)
SHARED = bytes.fromhex(
    "010300000001000000050000002eaeb1f3f500d33f7968b6253ad6633fdab6779dddead23f5de539cd58bc5abf5af5cea938"
    "08d33fd495f738eaa259bf4f9dafcfc405d33fc31f564246ed633f2eaeb1f3f500d33f7968b6253ad6633f"
)


def test_a_difference_and_an_intersection_that_miss_the_same_piece_are_redone_bg261():
    """GEOS 3.14.1 gives the skin back whole as the difference and nothing as the intersection: the areas add up,
    and the inner point of the difference is not in the piece that was left out."""
    assert _area(lib.difference(THIN_SKIN, SHARED)) == pytest.approx(_area(THIN_SKIN) - _area(SHARED), rel=1e-9)
    assert _area(lib.intersection(THIN_SKIN, SHARED)) == pytest.approx(_area(SHARED), rel=1e-6)


def test_the_regions_of_a_thin_section_with_a_web_in_its_tail_do_not_overlap_bg261():
    """The blade the long fuzzer drew: ``solid_regions`` refused it for the overlap that wrong difference left."""
    root, taper, pivot = 0.7927898813713585, 0.5292917238721968, 0.375
    length = 2.1105621293855146
    stations = [Station(0.0, root, Airfoil.naca4("4421"), twist=0.4, pitch_axis=pivot),
                Station(length, root * taper, Airfoil.naca4("4412"), twist=0.0, pitch_axis=pivot)]
    geo = BladeGeometry(stations, "3D-F-PA-10R", 0.004, spar_cap_thickness=0.008, shear_web_thickness=0.004,
                        pitch_axis=pivot, trailing_edge="pinch")
    names = {r.name for r in geo.section_at(1.554195074).solid_regions()}
    assert {"skin_suction_surface:trailing_edge", "spar_cap_pressure_surface"} <= names


def test_a_point_on_a_pieces_own_edge_does_not_refuse_a_right_overlay_bg261():
    """The point GEOS gives on a piece beside the first operand lies on their shared edge to 1e-17 m, which the first
    operand covers and the intersection does not hold: the section was refused for a right overlay."""
    from tests.test_shell_topology import _09_geo

    names = {r.name for r in _09_geo("2C-F-PA-0R").section_at(7.999).solid_regions()}
    assert {"spar_cap_suction_surface_0:bay_3", "spar_cap_suction_surface_0:leading_edge"} <= names


def test_a_web_whose_centre_stands_on_a_caps_face_does_not_refuse_a_right_overlay_bg261():
    """The centre of a short web is on the cap's own edge to round-off: covered by the cap, and not by the web's
    intersection with it. The overlay was right and the section was refused."""
    stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=12.0, pitch_axis=0.3),
                Station(4.0, 0.7, Airfoil.naca4("2412"), pitch_axis=0.3)]
    geo = BladeGeometry(stations, "5D-F-LE-0R", 0.004, spar_cap_thickness=0.012, shear_web_thickness=0.006,
                        pitch_axis=0.3, trailing_edge="pinch")
    with capture_events() as events:
        assert geo.section_at(1.25).solid_regions()
    assert not [e for e in events if e.where == "geos.lib"]     # and no overlay is redone


def test_a_wall_the_union_leaves_out_is_put_back_bg261():
    """GEOS 3.14.1 leaves the suction trailing skin (396 mm2) out of the union of the walls, and the trailing-edge bond
    took 8 mm2 of it: the regions of this section were refused. Either side of the station they are not."""
    from tests.test_shell_topology import _09_geo

    geo = _09_geo("5A-F-LC-0R")
    here, beside = ({r.name: r.area for r in geo.section_at(z).solid_regions()} for z in (5.917024955522259, 5.917))
    assert here.keys() == beside.keys()
    assert here["trailing_edge_bond"] == pytest.approx(beside["trailing_edge_bond"], rel=1e-5)


def test_a_union_of_round_off_slivers_is_not_refused_bg261():
    """Two slivers 1e-17 m wide, as overlays leave beside a shared edge: no point is inside them for certain, and the
    check on unions refused sections for them."""
    from implicit_geometry_kernel.geos import Polygon

    slivers = [Polygon([(0.4644322097711436, 0.34597882227060295), (0.4634106000701381, 0.3477093944911734),
                        (0.4640420397636031, 0.3466397570441127)]),
               Polygon([(0.2994238392143583, 0.1237229334859406), (0.29884251713304105, 0.1219436649299975),
                        (0.2992160816758811, 0.12308704424768045)])]
    assert _area(lib.unary_union([s.wkb for s in slivers])) < sum(s.area for s in slivers) + 1e-16
