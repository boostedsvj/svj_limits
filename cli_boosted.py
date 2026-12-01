"""
Scripts using building blocks in boosted_fits.py to create datacards
"""

import argparse, inspect, os, os.path as osp, re, json, itertools, sys, shutil, shlex, traceback
from pprint import pprint
from time import strftime, sleep
from copy import copy, deepcopy
from glob import glob

import numpy as np

import boosted_fits as bsvj

import ROOT # type: ignore
ROOT.RooMsgService.instance().setSilentMode(True)
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)

scripter = bsvj.Scripter()


@scripter
def run_mp():
    """
    Runs any scripter-exposed function in parallel.
    For each function call, inputs should be specified as command-line arguments in a single line of a txt file
    """
    npool = bsvj.pull_arg('--npool', type=int, default=8).npool
    fn_name = bsvj.pull_arg('function', type=str).function
    input_filename = bsvj.pull_arg('input', type=str).input

    fn = scripter.scripts[fn_name]
    with open(input_filename, 'r') as input_file:
        input = [{'fn': fn, 'fn_name': fn_name, 'line': line.rstrip()} for line in input_file]

    from multiprocessing import Pool
    p = Pool(npool)
    all_success = True
    for sig, success, logs in p.imap_unordered(run_mp_impl, input):
        if success:
            bsvj.logger.info(f'Finished {sig}')
        else:
            bsvj.logger.info(f'Failed {sig}')
            all_success = False
        bsvj.blank_logger.info('\n'.join(logs))
    p.close()
    p.join()
    if all_success:
        bsvj.logger.info('Finished pool')
    else:
        bsvj.logger.info('Failed pool')
        sys.exit(1)


def run_mp_impl(args):
    # send logs to queue
    bsvj.logger = bsvj.setup_loggers_boosted(stream=False, suff=str(os.getpid()))
    # decompose args
    fn = args['fn']
    input_line = args['line']
    fn_args = shlex.split(input_line)
    # each process in pool gets a copy of sys.argv, so they can be overwritten and reset independently
    success = True
    bsvj.logger.info(f"Running: {args['fn_name']} {' '.join(fn_args[1:])}")
    with bsvj.set_args(fn_args):
        try:
            fn()
        except Exception as e:
            bsvj.logger.error(traceback.format_exc())
            success = False
    return fn_args[0], success, bsvj.logger.queue


@scripter
def plot_scipy_fits():
    parser = argparse.ArgumentParser(inspect.stack()[0][3])
    parser.add_argument('rootfile', type=str)
    parser.add_argument('-o', '--plotdir', type=str, default='plots_bkgfits_%Y%m%d')
    parser.add_argument('-b', '--bdtcut', type=float, default=None)
    parser.add_argument('-n', '--npars', type=int, nargs='*')
    parser.add_argument('-p', '--pdftype', type=str, default=None, choices=bsvj.known_pdfs())

    args = parser.parse_args()
    plotdir = strftime(args.plotdir)
    if not osp.isdir(plotdir): os.makedirs(plotdir)

    import matplotlib.pyplot as plt # type: ignore
    bsvj.mpl_fontsizes()

    with bsvj.open_root(args.rootfile) as tf:

        def do_plot(tdir_name):
            tdir = tf.Get(tdir_name)
            bkg_hist = tdir.Get('Bkg')

            for pdf_type in bsvj.known_pdfs():
                if args.pdftype and pdf_type != args.pdftype: continue
                bsvj.logger.info('Fitting pdf_type=%s, tdir_name=%s', pdf_type, tdir_name)
                fig = plt.figure(figsize=(8,8))
                ax = fig.gca()
                binning, counts = bsvj.th1_binning_and_values(tdir.Get('Bkg'))
                bin_centers = np.array([.5*(l+r) for l, r in zip(binning[:-1], binning[1:])])
                # Bkg histogram
                ax.step(binning[:-1], counts, where='post', label='bkg {}'.format(tdir_name))
                # Fits
                if args.npars is not None and len(args.npars):
                    npars_iter = list(args.npars)
                else:
                    npars_iter = list(range(1,5) if pdf_type == 'alt' else range(2,6))
                for npars in npars_iter:
                    bsvj.logger.info('Fitting pdf_type=%s, tdir_name=%s, npars=%s', pdf_type, tdir_name, npars)
                    res = bsvj.fit_scipy(pdf_type, npars, bkg_hist)
                    y_pdf = bsvj.eval_expression(bsvj.pdf_expression(pdf_type, npars), [bin_centers] + list(res.x))
                    y_pdf = y_pdf/y_pdf.sum() * counts.sum()
                    chi2 = ((y_pdf-counts)**2 / y_pdf).sum() / (len(bin_centers) - npars)
                    label = '{}_npars{}, chi2={:.3f}, {}'.format(
                        pdf_type, npars, chi2,
                        ', '.join(['p{}={:.3f}'.format(i, v) for i, v in enumerate(res.x)])
                        )
                    ax.plot(bin_centers, y_pdf, label=label)
                ax.legend()
                ax.set_xlabel(r'$m_{T}$ (GeV)')
                ax.set_ylabel(r'$N_{events}$')
                ax.set_yscale('log')
                plt.savefig(osp.join(plotdir, tdir_name + '_' + pdf_type + '.png'), bbox_inches='tight')

        bdtcut = None
        if args.bdtcut is not None:
            tdir_name = 'bsvj_{:.1f}'.format(args.bdtcut).replace('.', 'p')
            do_plot(tdir_name)
        else:
            for tdir_name in [k.GetName() for k in tf.GetListOfKeys()]:
                do_plot(tdir_name)


@scripter
def plot_roofit_fits():
    parser = argparse.ArgumentParser(inspect.stack()[0][3])
    parser.add_argument('rootfile', type=str)
    parser.add_argument('-o', '--plotdir', type=str, default='plots_bkgfits_%Y%m%d')
    parser.add_argument('-b', '--bdtcut', type=float, default=None)
    parser.add_argument('-n', '--npars', type=int, nargs='*')
    parser.add_argument('-p', '--pdftype', type=str, default=None, choices=bsvj.known_pdfs())
    args = parser.parse_args()
    plotdir = strftime(args.plotdir)
    if not osp.isdir(plotdir): os.makedirs(plotdir)

    with bsvj.open_root(args.rootfile) as tf:

        def do_plot(tdir_name):
            tdir = tf.Get(tdir_name)
            bkg_hist = tdir.Get('Bkg')
            mt = bsvj.get_mt_from_th1(bkg_hist)
            for pdf_type in bsvj.known_pdfs():
                if args.pdftype and pdf_type != args.pdftype: continue
                bsvj.logger.info('Fitting pdf_type=%s, tdir_name=%s', pdf_type, tdir_name)
                if args.npars is not None and len(args.npars):
                    npars_iter = list(args.npars)
                else:
                    npars_iter = list(range(1,5) if pdf_type == 'alt' else range(2,6))
                for npars in npars_iter:
                    bsvj.logger.info('Fitting pdf_type=%s, tdir_name=%s, npars=%s', pdf_type, tdir_name, npars)
                    res_scipy = bsvj.fit_scipy(pdf_type, npars, bkg_hist)
                    if len(res_scipy.x) != npars:
                        raise Exception(
                            'Wrong number of fitted parameters.'
                            ' Found {} parameters in scipy fit result, but npars is {}.'
                            ' Scipy fit result:\n{}'
                            .format(len(res_scipy.x), npars, res_scipy)
                            )
                    res_roofit_only = bsvj.fit_roofit(pdf_type, npars, bkg_hist)
                    res_roofit_wscipy = bsvj.fit_roofit(pdf_type, npars, bkg_hist, init_vals=res_scipy.x)
                    bsvj.plot_pdf_for_various_fitresults(
                        bsvj.make_pdf(pdf_type, npars, bkg_hist, mt=mt, name=bsvj.uid()),
                        [res_scipy, res_roofit_only, res_roofit_wscipy],
                        bsvj.th1_to_datahist(bkg_hist, mt=mt),
                        osp.join(plotdir, '{0}_{1}_npar{2}.png'.format(tdir.GetName(), pdf_type, npars)),
                        labels=['Scipy only', 'RooFit only', 'RooFit init w/ scipy']
                        )
                    print('-'*60)
                    print('Summary of varous fit strategies')
                    print('\nScipy only:')
                    print(res_scipy)
                    print('\nRooFit with initial parameters from Scipy:')
                    res_roofit_wscipy.Print()
                    print('\nRooFit with initial parameters set to 1.:')
                    res_roofit_only.Print()

        if args.bdtcut is not None:
            tdir_name = 'bsvj_{:.1f}'.format(args.bdtcut).replace('.', 'p')
            do_plot(tdir_name)
        else:
            for tdir_name in [k.GetName() for k in tf.GetListOfKeys()]:
                do_plot(tdir_name)


@scripter
def gen_datacards():
    jsons = bsvj.get_jsons()
    regions = bsvj.pull_arg('--regions', type=str, nargs='+').regions
    mtmin = bsvj.pull_arg('--mtmin', type=float, default=None).mtmin
    mtmax = bsvj.pull_arg('--mtmax', type=float, default=None).mtmax
    gof_type = bsvj.pull_arg('--gof-type', type=str, default='rss', choices=bsvj.choices('gof')).gof_type
    norm_type = bsvj.pull_arg('--norm-type', type=str, default='theta', choices=bsvj.choices('norm')).norm_type
    if mtmin is not None: jsons["mt_min"] = mtmin
    if mtmax is not None: jsons["mt_max"] = mtmax
    nosyst = bsvj.pull_arg('--nosyst', default=False, action="store_true").nosyst
    asimov_bkg = bsvj.pull_arg('--asimov-bkg', default=False, action="store_true").asimov_bkg
    winner = bsvj.pull_arg('--winner', default=None, nargs=2, action="append").winner
    winners = {a:int(b) for a,b in winner} if winner is not None else {}
    brute = bsvj.pull_arg('--brute', default=False, action="store_true").brute
    npar = bsvj.pull_arg('--npar', type=int, default=2).npar
    npar_mc_max = bsvj.pull_arg('--npar-mc-max', type=int, default=6).npar_mc_max
    tf_from_mc = bsvj.pull_arg('--tf-from-mc', default=False, action="store_true").tf_from_mc
    basis = bsvj.pull_arg('--basis', default='Bernstein').basis
    basis_mc = bsvj.pull_arg('--basis-mc', default='Bernstein').basis_mc
    suff = bsvj.pull_arg('--suff', type=str, default='').suff
    ftest = bsvj.pull_arg('--ftest', default=False, action="store_true").ftest
    ntoys = bsvj.read_arg('-t', type=int, default=0).t
    # convention: 0 = short-circuit, 1 = long (n-1 vs. n), 2 = full (n-1, n-2, ... vs. n)
    ftest_length = bsvj.pull_arg('--ftest-length', type=int, default=0).ftest_length
    verbose = bsvj.pull_arg('--verbose', default=False, action="store_true").verbose

    # use npar arg as max value in saturated gof f-test
    if ftest:
        if norm_type!="rhalpha":
            raise ValueError(f"F-test using saturated GoF only implemented for rhalpha method, not {norm_type}")
        npar_vals = range(npar)
    else:
        npar_vals = [npar]

    # per-npar-value results
    results_npar = {}
    # n-1 vs. n comparison results (toy case)
    # format: results[(i,j)] = ((n1,gof1),(n2,gof2))
    # non-toy case: gof result for each n
    results = {} if ntoys>0 else []
    # format: n:gof
    results_for_aic = {}
    i_winner = None
    for ipar,npar in enumerate(npar_vals):
        npar_suff = suff
        if ftest:
            npar_name = f'npar{npar}'
            npar_suff = bsvj.joiner([suff,npar_name])
        input = bsvj.InputData(regions, norm_type, **jsons, asimov=asimov_bkg)
        dcfile = input.gen_datacard(nosyst=nosyst, gof_type=gof_type, winners=winners, brute=brute, npar=npar, npar_mc_max=npar_mc_max, tf_from_mc=tf_from_mc, basis=basis, basis_mc=basis_mc, suff=npar_suff, verbose=verbose)
        if ftest:
            # following sequence based on https://github.com/andrzejnovak/higgstocharm/blob/master/custom.py

            # per-npar-value operations
            result_npar = {}
            result_npar['dc'] = dcfile
            # remove toy arg for fit to data
            with bsvj.reset_sys_argv():
                bsvj.pull_arg('-t', type=int)
                cmd, outdir = cmd_datacard(dcfile)
                result_npar['bf'] = bf_datacard(cmd,outdir)
                goffile = gof_datacard(cmd,outdir,result_npar['bf'])
                result_npar['gof'] = collect_gof(goffile)
                # placeholder for later
                result_npar['toyfile'] = None
            results_npar[npar] = result_npar

            # n-1 vs. n comparisons
            if ntoys>0:
                if ipar==0: continue

                ipar_min = ipar-1
                if ftest_length==2:
                    ipar_min = 0
                for ipar1 in range(ipar-1, ipar_min-1, -1):
                    npar1 = npar - (ipar - ipar1)
                    cmd1, outdir1 = cmd_datacard(results_npar[npar1]['dc'])
                    # remake command including -t arg
                    cmd, outdir = cmd_datacard(dcfile)
                    # generate toys from n-1 (if not already done)
                    if results_npar[npar1]['toyfile'] is None:
                        results_npar[npar1]['toyfile'] = toy_datacard(cmd1,outdir1,ntoys)
                    # fit toys to n-1 and n
                    gof1file = gof_datacard(cmd1,outdir1,results_npar[npar1]['bf'],results_npar[npar1]['toyfile'])
                    gof1 = {
                        'toys': collect_gof(gof1file),
                        'data': results_npar[npar1]['gof']
                    }
                    gof2file = gof_datacard(cmd,outdir,result_npar['bf'],results_npar[npar1]['toyfile'])
                    gof2 = {
                        'toys': collect_gof(gof2file),
                        'data': result_npar['gof'],
                    }
                    results[(ipar1,ipar)] = ((npar1+1, gof1), (npar+1, gof2))
                    if ftest_length==0:
                        # shortcircuit toy-based ftest for speed
                        i_winner = bsvj.do_fisher_test(results, input.n_bins, a_crit=0.05, toys=True)
                        if i_winner==ipar1:
                            break
                        else:
                            i_winner = None
            else:
                results.append((npar+1, result_npar['gof'][0]))
            results_for_aic[npar+1] = result_npar['gof'][0]

    # conduct ftest
    # todo: allow reusing existing result (--cache arg? or --npar -1?)
    if ftest:
        npar_suff = f'_npar{npar}'
        dcname_base = osp.basename(dcfile).replace(npar_suff,'').replace('dc_','').replace('.txt','')
        if ntoys==0:
            bsvj.logger.warning("F-test w/o toys may not be accurate")
        if not i_winner:
            i_winner = bsvj.do_fisher_test(results, input.n_bins, a_crit=0.05, toys=ntoys>0)
        # alternative test
        bsvj.do_aic_test(results_for_aic, input.n_bins)
        # assign i_winner as the "main" datacard
        outdir = osp.dirname(dcfile)
        npar_suff = f'_npar{i_winner}'
        wfiles = glob(osp.join(outdir,f'*{dcname_base}{npar_suff}.*'))
        for wfile in wfiles:
            # leave intermediate f-test files for backup folder
            if osp.basename(wfile).startswith('higgsCombine'): continue
            # edit workspace location
            if wfile.endswith('.txt'):
                bsvj.pysed(wfile,wfile,[(npar_suff,'')])
            shutil.move(wfile, wfile.replace(npar_suff,''))
        # put others into a backup folder
        bakdir = osp.join(outdir,'ftest')
        if not osp.isdir(bakdir): os.makedirs(bakdir)
        bfiles = glob(osp.join(outdir,f'*{dcname_base}_npar*.*'))
        for bfile in bfiles:
            shutil.move(bfile, osp.join(bakdir,osp.basename(bfile)))
        # also save results in backup folder for histogramming etc.
        with open(osp.join(bakdir,f'{dcname_base}_ftest-results.py'), 'w') as resfile:
            resfile.write(f"winner = {i_winner}\n")
            resfile.write(f'nbins = {input.n_bins}\n')
            resfile.write("results = "+repr(results)+"\n")


def cmd_datacard(dcfile):
    # setup base command
    outdir = osp.dirname(dcfile)
    dc = bsvj.Datacard.from_txt(dcfile)
    cmd = bsvj.CombineCommand(dc)
    cmd.configure_from_command_line()
    cmd.name += osp.basename(dc.filename).replace('.txt','')

    return cmd, outdir


def bf_datacard(cmd, outdir):
    # run bestfit
    cmd_fit = bsvj.bestfit(cmd)
    cmd_fit.kwargs['--cminDefaultMinimizerStrategy'] = 0
    cmd_fit.kwargs['--robustFit'] = 1
    bsvj.run_combine_command(cmd_fit, outdir=outdir)

    return cmd_fit.outfile


# to compute GoF statistic on datacard
def gof_datacard(cmd, outdir, bffile, toyfile=None):
    # run saturated gof
    cmd_gof = cmd.copy()
    # use toys if provided
    if toyfile:
        cmd_gof.kwargs['--toysFile'] = toyfile
    cmd_gof.method = 'GoodnessOfFit'
    cmd_gof.kwargs['--algo'] = 'saturated'
    cmd_gof.kwargs['--cminDefaultMinimizerStrategy'] = 0
    cmd_gof.kwargs['--snapshotName'] = 'MultiDimFit'
    cmd_gof.args.add('--bypassFrequentistFit')
    cmd_gof.dc.filename = bffile
    bsvj.run_combine_command(cmd_gof, outdir=outdir)

    return cmd_gof.outfile


def toy_datacard(cmd, outdir, ntoys):
    # run GenerateOnly
    cmd_gen = bsvj.gen_toys(cmd)
    bsvj.run_combine_command(cmd_gen, outdir=outdir)

    return cmd_gen.outfile


# to process outputs from above for fisher test
def collect_gof(gof_file):
    # following https://github.com/andrzejnovak/higgstocharm/blob/master/new_plot_ftests.py
    out = {}
    try:
        file = ROOT.TFile.Open(gof_file)
        tree = file.Get("limit")
        for j in range(tree.GetEntries()):
            tree.GetEntry(j)
            # convert to nll
            if tree.limit > 0:
                out[j] = -2.0 * np.log(tree.limit)
    except:
        bsvj.logger.warning(f"Skipping {gof_file}")
        pass

    return out


def make_bestfit_and_scan_commands(txtfile, args=None):
    if args is None: args = sys.argv[1:]
    with bsvj.set_args(sys.argv[:1] + args):
        dc = bsvj.Datacard.from_txt(txtfile)
        cmd = bsvj.CombineCommand(dc)
        cmd.name += osp.basename(dc.filename).replace('.txt','')
        scan = bsvj.scan(cmd)
        scan.name += 'Scan'
        scan.configure_from_command_line(scan=True)
        bestfit = bsvj.bestfit(cmd)
        bestfit.name += 'Bestfit'
        bestfit.configure_from_command_line()
    return bestfit, scan


@scripter
def bestfit():
    txtfile = bsvj.pull_arg('datacard', type=str).datacard
    txtfile = osp.abspath(txtfile)

    outdir = bsvj.pull_arg('-o', '--outdir', type=str, default=strftime('bestfits_%Y%m%d')).outdir
    outdir = osp.abspath(outdir)

    range_auto = bsvj.pull_arg('--range_auto', type=float, nargs=3, default=None).range_auto
    rmin, rmax, rcount = range_auto if range_auto else (1, 2, 1) # Run at least once if item is not defined

    def check_boundary(r, outfile): # Check that the fit results is sufficient enough far away form the boundary
        file  = ROOT.TFile.Open(outfile)
        tree = file.Get("limit")
        tree.GetEntry(0) # Getting the first entry
        return np.abs(tree.r/r) <1.01 and np.abs(tree.r/r) >0.99

    for r in np.linspace(rmin, rmax, int(rcount)):
        dc = bsvj.Datacard.from_txt(txtfile)
        cmd = bsvj.CombineCommand(dc)
        cmd.configure_from_command_line()
        cmd = bsvj.bestfit(cmd)
        if range_auto is not None:
            cmd.add_range("r", -r, r)
        cmd.raw = ' '.join(sys.argv[1:])
        cmd.name += 'Bestfit_' + osp.basename(txtfile).replace('.txt','')
        status = bsvj.run_combine_command(cmd, logfile=cmd.logfile, outdir=outdir)
        # Detecting if any there is any problem with the fit
        if any(x for x in status if "WARNING: MultiDimFit failed" in x): # Directly look if there is a report in the combine command output
            bsvj.logger.info("Best fit failed, expanding r range")
        elif check_boundary(r, cmd.outfile):
            bsvj.logger.info("Fit is too close to assigned boundary, refitting with extended boundary")
        else: # Best fit found, simply break
            break


@scripter
def gentoys():
    """
    Generate toys from datacards
    """
    datacards = bsvj.pull_arg('datacards', type=str, nargs='+').datacards
    outdir = bsvj.pull_arg('-o', '--outdir', type=str, default=strftime('toys_%Y%m%d')).outdir
    bsvj.logger.info(f'Output will be moved to {outdir}')

    for dc_file in datacards:
        dc = bsvj.Datacard.from_txt(dc_file)
        cmd = bsvj.CombineCommand(dc)
        cmd.configure_from_command_line()
        cmd.name += osp.basename(dc.filename).replace('.txt','')

        # Some specific settings for toy generation
        cmd = bsvj.gen_toys(cmd)

        bsvj.run_combine_command(cmd, outdir=outdir)


@scripter
def fittoys2():
    infiles = bsvj.pull_arg('infiles', type=str, nargs='+').infiles
    outdir = bsvj.pull_arg('-o', '--outdir', type=str, default=strftime('fittoys_%Y%m%d')).outdir
    bsvj.logger.info(f'Output will be moved to {outdir}')

    # Sort datacards and toysfiles
    datacards = []
    toysfiles = []
    for f in infiles:
        if 'GenerateOnly' in f:
            toysfiles.append(f)
        else:
            datacards.append(f)

    # Submit fit per datacard
    for dc_file in datacards:
        name = osp.basename(dc_file).replace('.txt','')
        dc = bsvj.Datacard.from_txt(dc_file)
        cmd = bsvj.CombineCommand(dc)
        cmd.configure_from_command_line()
        cmd = bsvj.bestfit(cmd)
        cmd.name += name

        for tf in toysfiles:
            if name in tf:
                cmd.kwargs['--toysFile'] = tf
                break
        else:
            raise Exception(
                f'Could not find a toy file for datacard {dc_file}; available toy files:\n'
                + "\n".join(toysfiles)
                )

        bsvj.run_combine_command(cmd, outdir=outdir)


@scripter
def fittoys():
    # cmdFit="combine ${DC_NAME_ALL}
    #    -M FitDiagnostics
    #    -n ${fitName}
    #    --toysFile higgsCombine${genName}.GenerateOnly.mH120.123456.root
    #    -t ${nTOYS}
    #    -v
    #    -1
    #    --toysFrequentist
    #    --saveToys
    #    --expectSignal ${expSig}
    #    --rMin ${rMin}
    #    --rMax ${rMax}
    #    --savePredictionsPerToy
    #    --X-rtd MINIMIZER_MaxCalls=100000
    #    --setParameters $SetArgFitAll
    #    --freezeParameters $FrzArgFitAll
    #    --trackParameters $TrkArgFitAll"

    datacards = bsvj.pull_arg('datacards', type=str, nargs='+').datacards
    outdir = bsvj.pull_arg('-o', '--outdir', type=str, default=strftime('toyfits_%Y%m%d')).outdir

    for dc_file in datacards:
        dc = bsvj.Datacard.from_txt(dc_file)
        cmd = bsvj.CombineCommand(dc)
        cmd.configure_from_command_line()
        cmd.name += osp.basename(dc.filename).replace('.txt','')

        cmd.method = 'FitDiagnostics'
        cmd.kwargs.pop('--algo', None)
        cmd.args.add('--toysFrequentist')
        cmd.args.add('--saveToys')
        cmd.args.add('--savePredictionsPerToy')
        cmd.args.add('--noPreFitValue')
        cmd.kwargs['--X-rtd'] = 'MINIMIZER_MaxCalls=100000'

        toysFile = bsvj.pull_arg('--toysFile', required=True, type=str).toysFile

        if not '-t' in cmd.kwargs:
            with bsvj.open_root(toysFile) as f:
                cmd.kwargs['-t'] = f.Get('limit').GetEntries()

        assert '-t' in cmd.kwargs
        assert '--expectSignal' in cmd.kwargs

        bsvj.run_combine_command(cmd, outdir=outdir)

@scripter
def fithessian():
    datacards = bsvj.pull_arg('datacards', type=str, nargs='+').datacards
    outdir = bsvj.pull_arg('-o', '--outdir', type=str, default=strftime('hessianfits_%Y%m%d')).outdir

    for dc_file in datacards:
        dc = bsvj.Datacard.from_txt(dc_file)
        cmd = bsvj.CombineCommand(dc)
        cmd.configure_from_command_line()
        cmd.name += osp.basename(dc.filename).replace('.txt','')

        cmd.method = 'FitDiagnostics'
        cmd.kwargs.pop('--algo', None)
        cmd.args.add('--saveWorkspace')
        cmd.args.add('--saveShapes')
        cmd.args.add('--noPreFitValue')
        if '-t' in cmd.kwargs: cmd.args.add('--saveToys')
        cmd.kwargs['--X-rtd'] = ['REMOVE_CONSTANT_ZERO_POINT=1']
        cmd.kwargs['--X-rtd'].append('MINIMIZER_MaxCalls=100000')

        assert '--expectSignal' in cmd.kwargs

        bsvj.run_combine_command(cmd, outdir=outdir)

@scripter
def impacts():
    dc_file = bsvj.pull_arg('datacard', type=str).datacard
    nfits = bsvj.pull_arg('--nfits', type=int, default=1).nfits

    dc = bsvj.Datacard.from_txt(osp.abspath(dc_file))
    base_cmd = bsvj.CombineCommand(dc)
    base_cmd.configure_from_command_line()
    if '--toysFrequentist' in base_cmd.args:
        base_cmd.args.remove('--toysFrequentist')

    workdir = os.path.join(strftime(f'impacts_cli_%Y%m%d'), osp.basename(dc_file).replace(".txt",""))
    bsvj.logger.info(f'Executing from {workdir}')
    if not bsvj.DRYMODE:
        os.makedirs(workdir, exist_ok=True)
        os.chdir(workdir)

    # Initial fit
    cmd = base_cmd.copy()
    cmd.kwargs['--algo'] = 'singles'
    cmd.kwargs['--redefineSignalPOIs'] = 'r'
    cmd.kwargs['--floatOtherPOIs'] = 1
    cmd.kwargs['--saveInactivePOI'] = 1
    cmd.args.add('--saveWorkspace')
    cmd.name = '_initialFit_Test'
    if osp.isfile(cmd.outfile):
        bsvj.logger.warning(
            f'Initial fit output already exists, not running initial fit command: {cmd}'
        )
    else:
        bsvj.run_combine_command(cmd, logfile=cmd.logfile)
    initial_fit_outfile = cmd.outfile.replace(f".{cmd.seed}.root", ".root")

    systs = []
    for syst in dc.syst_names_independent:
        if 'mcstat' in syst: continue
        if syst in base_cmd.freeze_parameters: continue
        systs.append(syst)
    for syst in [x[0] for x in dc.extargs]:
        if syst.startswith('tf_'):
            systs.append(syst)
    bsvj.logger.info(f'Doing systematics: {" ".join(systs)}')

    # calculate all impacts
    combinetool_dofit_cmd = base_cmd.copy()
    combinetool_dofit_cmd.exe = 'combineTool.py'
    combinetool_dofit_cmd.method = 'Impacts'
    combinetool_dofit_cmd.dc.filename = osp.abspath(initial_fit_outfile)
    combinetool_dofit_cmd.kwargs['-m'] = 120
    combinetool_dofit_cmd.args.add('--doFits')
    combinetool_dofit_cmd.kwargs['--parallel'] = nfits
    combinetool_dofit_cmd.named.update(systs)
    combinetool_dofit_cmd.kwargs['--redefineSignalPOIs'] = 'r'
    combinetool_dofit_cmd.name = 'Test'
    bsvj.run_combine_command(combinetool_dofit_cmd, logfile=cmd.logfile)

    # combine all impacts
    impact_file = 'impacts.json'
    combinetool_json_cmd = (
        f'combineTool.py -M Impacts'
        f' -d {initial_fit_outfile} -m 120 -o {impact_file}'
        f' --named {",".join(systs)} --redefineSignalPOIs r'
        )
    bsvj.run_command(combinetool_json_cmd)

    # flatParams get a RooUniform prior by default in the seed_fit combine; combineTool then types them "Unrecognised"
    # with a zero-width prefit, which plotImpacts.py divides by: label them "Unconstrained" (impact shown, no pull)
    with open(impact_file,'r') as ifile:
        impacts_orig = json.load(ifile)
    for p in impacts_orig["params"]:
        if p["type"]=="Unrecognised" and p["prefit"][0]==p["prefit"][2]:
            p["type"] = "Unconstrained"
    with open(impact_file,'w') as ofile:
        json.dump(impacts_orig, ofile, sort_keys=True, indent=2, separators=(',', ': '))
    orig_params = impacts_orig["params"]

    # default impact plot w/ all systs
    plot_impacts_cmd = (
        f'plotImpacts.py'
        f' -i {impact_file} --label-size 0.047'
        f' -o impacts'
        )
    bsvj.run_command(plot_impacts_cmd)

    # modify impact json to remove bkg systs
    def modified_impact_plots(params, suff):
        new_impacts = deepcopy(impacts_orig)
        new_impacts["params"] = params
        new_impact_file = f'impacts_{suff}.json'
        with open(new_impact_file,'w') as ofile:
            json.dump(new_impacts, ofile, sort_keys=True, indent=2, separators=(',', ': '))
        new_impacts_cmd = (
            f'plotImpacts.py'
            f' -i {new_impact_file} --label-size 0.047'
            f' -o impacts_{suff}'
        )
        bsvj.run_command(new_impacts_cmd)

    # Running with no background fits (for function fit method, for rhalphabet, we remove all transfer factor related values
    modified_impact_plots([p for p in orig_params if "bkg" not in p["name"].lower() and "tf_" not in p["name"].lower()], "_nobkg")
    # Excluding the tf_data transfer factor fit (as this is much larger than anything else)
    modified_impact_plots([p for p in orig_params if "tf_data" not in p["name"].lower()], "_excludeTFData")
    # Excluding the CR bin parameters (transfer factor parameters and signal systs only; the tf_ parameters are listed twice)
    no_crbins = {p["name"]: p for p in orig_params if not p["name"].startswith("bkgparam_mtbin")}
    modified_impact_plots(list(no_crbins.values()), "_noCRbins")


@scripter
def likelihood_scan():
    """
    Runs a likelihood scan on a datacard
    """
    outdir = bsvj.pull_arg('-o', '--outdir', type=str, default=strftime('scans_%Y%m%d')).outdir
    auto_nll = bsvj.pull_arg('--auto_nll', type=float, default=None, nargs="*", help="Automatically scale r_scan range such that the maximum nll lands within the given range").auto_nll
    r_max = bsvj.pull_arg('--r_max', type=float, default=None, help="Running a fix r scan from 0 to given max value").r_max
    txtfile = bsvj.pull_arg('datacard', type=str).datacard
    bestfit, scan = make_bestfit_and_scan_commands(txtfile)

    bsvj.run_combine_command(bestfit, logfile=bestfit.logfile, outdir=outdir)

    if r_max is not None:
        scan.add_range("r", 0, r_max)
        bsvj.run_combine_command(scan, logfile=scan.logfile, outdir=outdir)
        return # Early exit as no iteration is required
    elif auto_nll is not None:
        assert len(auto_nll)==2, "Auto NLL must specicfy the lower and upper bound of maximum NLL"
    nll_lower, nll_upper = auto_nll
    nll_center = (nll_lower + nll_upper)/2

    scan_success = False
    r_current = 2.0
    r_min, r_max = 0.01, 10000
    scan_count = 0
    outfile_orig = scan.outfile
    while not scan_success:
        scan.add_range("r", 0, r_current)
        scan.outfile = outfile_orig # Reset the output file (as this will be changed by the run execution)
        bsvj.run_combine_command(scan, logfile=scan.logfile, outdir=outdir)
        tfile = ROOT.TFile.Open(scan.outfile)
        tree = tfile.Get("limit")
        max_nll = 0.001
        for i in range(tree.GetEntries()):
            tree.GetEntry(i)
            max_nll = np.max([tree.deltaNLL, max_nll])
        # Assuming the likelihood close to what we have is roughly paraboloic to estimate
        # how far to extend the range
        if max_nll < nll_lower and r_current < r_max and scan_count < 20:
            scale_factor = np.min([r_max, (nll_center/max_nll)**0.5])
            r_current *= scale_factor
            scan_count = scan_count + 1
            bsvj.logger.info(f"Maximum DeltaNLL too small ({max_nll}), extending scan range to ({r_current}, scaling by {scale_factor})")
        elif max_nll > nll_upper and r_current > r_min and scan_count < 20:
            scale_factor = np.max([r_min, (nll_center/max_nll)**0.5])
            r_current *= scale_factor
            scan_count = scan_count + 1
            bsvj.logger.info(f"Maximum DeltaNLL too large ({max_nll}), shrinking scan range to ({r_current}, scaling by {scale_factor})")
        else:
            scan_success = True


@scripter
def printws():
    """
    Prints a workspace contents
    """
    parser = argparse.ArgumentParser(inspect.stack()[0][3])
    parser.add_argument('rootfile', type=str)
    parser.add_argument('-w', '--workspace', type=str)
    args = parser.parse_args()
    with bsvj.open_root(args.rootfile) as f:
        ws = bsvj.get_ws(f, args.workspace)
    ws.Print()
    return ws


@scripter
def remove_fsr():
    dc_files = bsvj.pull_arg('dcfiles', type=str, nargs='+').dcfiles
    for dc_file in dc_files:
        dc = bsvj.Datacard.from_txt(dc_file)
        dc.systs = [s for s in dc.systs if s[0] != 'fsr']
        bsvj.logger.info(f'Overwriting {dc_file}')
        with open(dc_file, 'w') as f:
            f.write(bsvj.parse_dc(dc))


if __name__ == '__main__':
    bsvj.debug(bsvj.pull_arg('-d', '--debug', action='store_true').debug)
    bsvj.drymode(bsvj.pull_arg('--dry', action='store_true').dry)
    scripter.run()
