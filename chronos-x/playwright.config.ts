import {defineConfig} from '@playwright/test';

const port=4179;
export default defineConfig({
 testDir:'./tests',testMatch:'**/*.spec.ts',workers:2,timeout:60000,expect:{timeout:10000},
 reporter:'list',outputDir:'test-results',
 use:{baseURL:'http://127.0.0.1:'+port,viewport:{width:1440,height:1024},channel:'chrome',trace:'retain-on-failure',
  launchOptions:{args:['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader']}},
 webServer:{command:'npm.cmd run preview -- --host 127.0.0.1 --strictPort --port '+port,url:'http://127.0.0.1:'+port,timeout:30000},
});
