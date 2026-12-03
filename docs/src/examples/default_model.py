# default model input.
default_model = {
    "model": "unknown",
    "group": "C1",  # PG or SG tag (MPG/MSG are not supported).
    "cell": {},
    "spinful": False,
    # acceptable orbital names (tesseral) in site:
    #   s, p=(px, py, pz), d=(dv, dxy, dxz, dyz, du), f=(fc, fs, fbz, f3, fx, fy, faz).
    #   (Ver.3 renamed f2, f1, f3x, f3y to fc, fs, fx, fy.)
    #   (s,u), (s,d), ...
    #   (1/2,s), (1/2,p), (3/2,p), (3/2,d), (5/2,d), (5/2,f), (7/2,f).
    "site": {},
    "bond": [],
    "SAMB_select": {  # select combined SAMB.
        "X": ["Q", "G"],  # type, "Q/G/M/T", []=all.
        "l": [],  # rank, []=all.
        "Gamma": [],  # "IR"=identity, []=all, "..."/["...","..."]=specified irreps.
        "s": [],  # spin, 0/1, []=all.
    },
    "atomic_select": {  # select atomic SAMB.
        "X": [],  # type, "Q/G/M/T", []=all.
        "l": [],  # rank, []=all.
        "Gamma": [],  # "IR"=identity, []=all, "..."/["...","..."]=specified irreps.
        "s": [],  # spin, 0/1, []=all.
    },
    "site_select": {  # select site-cluster SAMB.
        "l": [],  # rank, []=all.
        "Gamma": [],  # "IR"=identity, []=all, "..."/["...","..."]=specified irreps.
    },
    "bond_select": {  # select bond-cluster SAMB.
        "X": [],  # type, "Q/G/M/T", []=all.
        "l": [],  # rank, []=all.
        "Gamma": [],  # "IR"=identity, []=all, "..."/["...","..."]=specified irreps.
    },
    "toroidal_priority": False,
    # coset of the group H in a parent P (PG and SG): the SAMB moved by a representative g of a coset g H, and the
    # weights of the eigenvalues of g on the parent structure.
    #   None: g of the first coset in the direct parent, False: no analysis,
    #   {"parent": "SG:164", "rep": "-1:[0,0,0]"} or a list of them: the parent (any supergroup, with "embedding"
    #   optionally) and the representative (an operation of a coset of H in the parent, Group.global_info()["coset"]).
    "coset": None,
    "coset_weight": True,  # calculate the weights on the parent structure ?
    # create the inversion model instead: the image of the model under the first coset (inversion) of a chiral group
    # (77 groups), with the representative sites and bonds that the eps/U of "coset" assume; the model name gets "_inv".
    # Ignored for the other groups.
    "create_inversion_model": False,
    "qtdraw": {
        "create": True,  # create QtDraw file ?
        "mode": "standard",  # mode, "standard/detail".
        "view": None,  # [a,b,c], if None, default=[6,5,1].
        #
        "rep_site": True,  # show representative site ?
        "rep_bond": True,  # show representative bond ?
        #
        "max_neighbor": 5,  # max. neighbor to draw.
        "cell_mode": None,  # "off/single/all", if None, single for SG, off for PG.
        "scale": None,  # default or magnification scale.
        "site_radius": 0.07,  # base site radius.
        "bond_width": 0.02,  # base bond width.
    },
    "pdf": {
        "create": True,  # create PDF file ?
        "common_samb": True,  # display common SAMB ?
        "harmonics": True,  # display harmonics ?
        "max_neighbor": 5,  # max. neighbor to write (None: all).
    },
}
